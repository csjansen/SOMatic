#include "metacluster.hpp"

#include <algorithm>
#include <cmath>
#include <numeric>
#include <set>

#include "hexgrid.hpp"
#include "random.hpp"

// The order and the precision of the sums below match the original, which
// stores floats but does each sum in double. They decide close calls.

namespace somatic {
namespace {

// A table of floats with one row per sample and one column per cluster, so
// that a unit can be compared with all clusters at once.
struct Centres {
    int clusters, dims;
    std::vector<float> values;

    Centres(int k, int p) : clusters(k), dims(p), values(size_t(k) * p) {}
    float* sample(int p) { return values.data() + size_t(p) * clusters; }
    const float* sample(int p) const { return values.data() + size_t(p) * clusters; }
    void set(int k, const float* unit) {
        for (int p = 0; p < dims; ++p) sample(p)[k] = unit[p];
    }
};

class Trial {
public:
    Trial(const Som& som, int clusters, Metric metric, uint32_t seed)
        : som_(som), n_(som.units()), k_(clusters), p_(som.dims), metric_(metric), random_(seed),
          units_(som.values.begin(), som.values.end()), centres_(clusters, som.dims),
          distances_(size_t(n_) * clusters) {}

    Metaclustering run(int dimensionality, int rounds) {
        pickStartingCentres();
        settleCentres(rounds);
        std::vector<int> seeds = pickSeeds();
        std::vector<std::vector<int>> members = grow(seeds);
        Metaclustering result{std::vector<int>(n_), score(members, dimensionality == -1 ? p_ : dimensionality)};
        for (int k = 0; k < k_; ++k)
            for (const int unit : members[k]) result.cluster[unit] = k;
        return result;
    }

private:
    const Som& som_;
    const int n_, k_, p_;
    const Metric metric_;
    Random random_;
    std::vector<float> units_;
    Centres centres_;
    std::vector<float> distances_;  // unit x cluster

    const float* unit(int i) const { return units_.data() + size_t(i) * p_; }
    float* distancesFrom(int i) { return distances_.data() + size_t(i) * k_; }

    // Random units, skipping any whose profile was already picked.
    void pickStartingCentres() {
        std::vector<int> order(n_);
        std::iota(order.begin(), order.end(), 0);
        random_.shuffle(order);
        std::set<std::vector<float>> seen;
        int found = 0;
        for (const int i : order) {
            if (found == k_) break;
            if (seen.insert({unit(i), unit(i) + p_}).second) centres_.set(found++, unit(i));
        }
        if (found < k_)
            throw Error("The map has only " + std::to_string(found) + " different units, too few for " +
                        std::to_string(k_) + " metaclusters");
    }

    void compare(int i, float* out) {
        const float* values = unit(i);
        if (metric_ == Metric::Euclid) {
            std::fill(out, out + k_, 0.0f);
            for (int p = 0; p < p_; ++p) {
                const float* centre = centres_.sample(p);
                const float value = values[p];
                for (int k = 0; k < k_; ++k) {
                    const double gap = centre[k] - value;
                    out[k] = float(out[k] + gap * gap);
                }
            }
            for (int k = 0; k < k_; ++k) out[k] = std::sqrt(out[k] / float(p_));
            return;
        }
        std::vector<double> centreMean(k_), centreSpread(k_), together(k_);
        double mean = 0, spread = 0;
        if (metric_ == Metric::Pearson) {
            for (int p = 0; p < p_; ++p) {
                mean += values[p];
                for (int k = 0; k < k_; ++k) centreMean[k] += centres_.sample(p)[k];
            }
            mean /= p_;
            for (double& centre : centreMean) centre /= p_;
        }
        for (int p = 0; p < p_; ++p) {
            const double a = values[p] - mean;
            const float* centre = centres_.sample(p);
            spread += a * a;
            for (int k = 0; k < k_; ++k) {
                const double b = centre[k] - centreMean[k];
                centreSpread[k] += b * b;
                together[k] += b * a;
            }
        }
        spread = std::sqrt(spread / p_);
        for (int k = 0; k < k_; ++k) {
            const double centre = std::sqrt(centreSpread[k] / p_);
            out[k] = float(1 - (spread == 0 || centre == 0 ? kNoSimilarity : (together[k] / p_) / (centre * spread)));
        }
    }

    // k-means. A cluster left without units restarts from a random one.
    void settleCentres(int rounds) {
        std::vector<int> cluster(n_, 0), size(k_);
        for (int round = 0; rounds == 0 || round < rounds; ++round) {
            bool changed = round == 0;
            std::fill(size.begin(), size.end(), 0);
            for (int i = 0; i < n_; ++i) {
                float* distances = distancesFrom(i);
                compare(i, distances);
                const int nearest = int(std::min_element(distances, distances + k_) - distances);
                changed |= nearest != cluster[i];
                cluster[i] = nearest;
                ++size[nearest];
            }
            for (int k = 0; k < k_; ++k) {
                if (size[k] > 0) continue;
                const int i = random_.below(n_);
                centres_.set(k, unit(i));
                --size[cluster[i]];
                ++size[k];
                cluster[i] = k;
                changed = true;
            }
            if (!changed) return;

            std::fill(centres_.values.begin(), centres_.values.end(), 0.0f);
            for (int i = 0; i < n_; ++i)
                for (int p = 0; p < p_; ++p) centres_.sample(p)[cluster[i]] += unit(i)[p];
            for (int p = 0; p < p_; ++p)
                for (int k = 0; k < k_; ++k) centres_.sample(p)[k] = size[k] ? centres_.sample(p)[k] / float(size[k]) : 0;
        }
    }

    // The unit nearest to each centre. When two centres share one, the earlier
    // cluster gets a random centre and all of them pick again.
    std::vector<int> pickSeeds() {
        for (;;) {
            for (int i = 0; i < n_; ++i) compare(i, distancesFrom(i));
            std::vector<int> seeds(k_), owner(n_, -1);
            for (int k = 0; k < k_; ++k) {
                for (int i = 1; i < n_; ++i)
                    if (distancesFrom(i)[k] < distancesFrom(seeds[k])[k]) seeds[k] = i;
                owner[seeds[k]] = k;
            }
            bool allDifferent = true;
            for (int k = 0; k < k_; ++k) {
                if (owner[seeds[k]] == k) continue;
                centres_.set(k, unit(random_.below(n_)));
                allDifferent = false;
            }
            if (allDifferent) return seeds;
        }
    }

    // Each round, every cluster takes the free units next to it that are
    // within `reach` of its centre. The reach goes up in steps of 0.01 until
    // one can be taken, and then starts again from the bottom.
    std::vector<std::vector<int>> grow(const std::vector<int>& seeds) {
        std::vector<std::vector<int>> members(k_), border(k_);
        std::vector<int> owner(n_, -1);
        std::vector<std::vector<char>> onBorder(k_, std::vector<char>(n_));
        std::vector<std::pair<int, int>> taken;  // cluster, unit
        for (int k = 0; k < k_; ++k) {
            owner[seeds[k]] = k;
            taken.emplace_back(k, seeds[k]);
        }
        const std::vector<float> steps = reachSteps();
        int left = n_ - k_;
        size_t step = 0;
        for (;;) {
            std::stable_sort(taken.begin(), taken.end(), [](auto& a, auto& b) { return a.first < b.first; });
            for (const auto& [k, i] : taken) {
                members[k].push_back(i);
                for (const int next : touchingUnits(som_.rows, som_.cols, i))
                    if (owner[next] == -1 && !onBorder[k][next]) {
                        onBorder[k][next] = 1;
                        border[k].push_back(next);
                    }
            }
            taken.clear();
            if (left == 0) return members;

            float closest = INFINITY;
            for (int k = 0; k < k_; ++k) {
                auto& units = border[k];
                units.erase(std::remove_if(units.begin(), units.end(), [&](int i) { return owner[i] != -1; }), units.end());
                for (const int i : units) closest = std::min(closest, distancesFrom(i)[k]);
            }
            const auto enough = std::lower_bound(steps.begin() + step, steps.end(), closest);
            float reach = enough == steps.end() ? closest : *enough;
            for (int k = 0; k < k_; ++k)
                for (const int i : border[k])
                    if (owner[i] == -1 && distancesFrom(i)[k] <= reach) {
                        owner[i] = k;
                        taken.emplace_back(k, i);
                        --left;
                        reach = steps[0];
                    }
            step = 1;
        }
    }

    // 0.01, 0.02, ... added up in float, as far as the largest distance or
    // until a float is too coarse to go on.
    std::vector<float> reachSteps() const {
        const float largest = *std::max_element(distances_.begin(), distances_.end());
        std::vector<float> steps{.01f};
        while (steps.back() < largest) {
            const float next = float(steps.back() + .01);
            if (next == steps.back()) break;
            steps.push_back(next);
        }
        if (steps.size() == 1) steps.push_back(float(steps[0] + .01));
        return steps;
    }

    // Akaike information criterion.
    float score(const std::vector<std::vector<int>>& members, int dimensionality) const {
        std::vector<float> mapVariance(p_);
        for (int p = 0; p < p_; ++p) {
            float mean = 0, total = 0;
            for (int i = 0; i < n_; ++i) mean += unit(i)[p];
            mean /= n_;
            for (int i = 0; i < n_; ++i) {
                const double gap = unit(i)[p] - mean;
                total = float(total + gap * gap);
            }
            mapVariance[p] = n_ > 1 ? total / (n_ - 1) : total;
        }
        float likelihood = 0;
        for (const auto& cluster : members) {
            float sum = 0;
            for (int p = 0; p < p_; ++p) {
                float mean = 0, squares = 0;
                for (const int i : cluster) mean += unit(i)[p];
                if (!cluster.empty()) mean /= float(cluster.size());
                for (const int i : cluster) {
                    const double gap = unit(i)[p] - mean;
                    squares = float(squares + gap * gap);
                }
                if (!cluster.empty()) squares /= float(cluster.size());  // now the variance
                sum = float(sum + std::log(squares + mapVariance[p]) / 2.0);
            }
            likelihood += -1 * int(cluster.size()) * sum;
        }
        return -2 * likelihood + 4 * k_ * dimensionality;
    }
};

}  // namespace

Metaclustering metacluster(const Som& som, int clusters, int dimensionality, Metric metric, int rounds,
                           uint32_t seed) {
    return Trial(som, clusters, metric, seed).run(dimensionality, rounds);
}

}  // namespace somatic
