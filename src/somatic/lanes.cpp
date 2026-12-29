#include "lanes.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>

#include "parallel.hpp"

// On x86 Linux the compiler builds each loop below for AVX-512, AVX2 and plain
// SSE2, and the program picks one when it starts. Elsewhere it builds one.
#if defined(__x86_64__) && defined(__linux__) && !defined(SOMATIC_NO_MULTIVERSION)
#define SOMATIC_FOR_EACH_CPU __attribute__((target_clones("avx512f", "avx2", "default")))
#else
#define SOMATIC_FOR_EACH_CPU
#endif
#define SOMATIC_INLINE inline __attribute__((always_inline))

namespace somatic {
namespace {

using Vector = double __attribute__((vector_size(64), may_alias));
constexpr int kVectorLanes = sizeof(Vector) / sizeof(double);
constexpr int kVectors = kLanes / kVectorLanes;
static_assert(kVectors == 4, "the loops below are written for four vectors");

struct Profile {
    const double* values;
    double squares = 0;            // Cosine
    double mean = 0, spread = 0;   // Pearson
};

Profile describe(const double* values, int dims, Metric metric) {
    Profile profile{values};
    if (metric == Metric::Cosine) {
        for (int d = 0; d < dims; ++d) profile.squares += values[d] * values[d];
    } else if (metric == Metric::Pearson) {
        for (int d = 0; d < dims; ++d) profile.mean += values[d];
        profile.mean /= dims;
        for (int d = 0; d < dims; ++d) profile.spread += (values[d] - profile.mean) * (values[d] - profile.mean);
        profile.spread = std::sqrt(profile.spread / dims);
    }
    return profile;
}

// Applies the pending passes to one row of a group. kPasses is 0 or 1 in the
// common cases, so that they carry no loop; -1 means "use `passes`".
template <int kPasses>
SOMATIC_INLINE void moveRow(Vector* row, double last, const double* const* weights, int passes) {
    if (kPasses == 0) return;
    const int count = kPasses > 0 ? kPasses : passes;
    for (int p = 0; p < count; ++p) {
        const Vector* weight = reinterpret_cast<const Vector*>(weights[p]);
        row[0] += weight[0] * (last - row[0]);
        row[1] += weight[1] * (last - row[1]);
        row[2] += weight[2] * (last - row[2]);
        row[3] += weight[3] * (last - row[3]);
    }
}

template <int kPasses>
SOMATIC_INLINE void euclid(double* group, int dims, const double* last, const double* const* weights, int passes,
                           const Profile& next, double* out) {
    Vector s0{}, s1{}, s2{}, s3{};
    for (int d = 0; d < dims; ++d) {
        Vector* row = reinterpret_cast<Vector*>(group + size_t(d) * kLanes);
        moveRow<kPasses>(row, kPasses ? last[d] : 0, weights, passes);
        const double x = next.values[d];
        const Vector d0 = x - row[0], d1 = x - row[1], d2 = x - row[2], d3 = x - row[3];
        s0 += d0 * d0;
        s1 += d1 * d1;
        s2 += d2 * d2;
        s3 += d3 * d3;
    }
    Vector* sums = reinterpret_cast<Vector*>(out);
    sums[0] = s0, sums[1] = s1, sums[2] = s2, sums[3] = s3;
}

// As euclid<0>(), but gives up on a group as soon as none of its units can be
// nearer than `limit`. A sum of squares only grows, so the winner is the same.
SOMATIC_INLINE bool euclidWithin(double limit, const double* group, int dims, const Profile& next, double* out) {
    constexpr int kStride = 16;
    Vector s0{}, s1{}, s2{}, s3{};
    for (int begin = 0; begin < dims; begin += kStride) {
        const int end = begin + kStride < dims ? begin + kStride : dims;
        for (int d = begin; d < end; ++d) {
            const Vector* row = reinterpret_cast<const Vector*>(group + size_t(d) * kLanes);
            const double x = next.values[d];
            const Vector d0 = x - row[0], d1 = x - row[1], d2 = x - row[2], d3 = x - row[3];
            s0 += d0 * d0;
            s1 += d1 * d1;
            s2 += d2 * d2;
            s3 += d3 * d3;
        }
        const Vector a = s0 < s1 ? s0 : s1, b = s2 < s3 ? s2 : s3, low = a < b ? a : b;
        bool within = false;
        for (int i = 0; i < kVectorLanes; ++i) within |= low[i] <= limit;
        if (!within) return false;
    }
    Vector* sums = reinterpret_cast<Vector*>(out);
    sums[0] = s0, sums[1] = s1, sums[2] = s2, sums[3] = s3;
    return true;
}

template <int kPasses>
SOMATIC_INLINE void cosine(double* group, int dims, const double* last, const double* const* weights, int passes,
                           const Profile& next, double* out) {
    alignas(64) double products[kLanes], squares[kLanes];
    {
        Vector p0{}, p1{}, p2{}, p3{}, s0{}, s1{}, s2{}, s3{};
        for (int d = 0; d < dims; ++d) {
            Vector* row = reinterpret_cast<Vector*>(group + size_t(d) * kLanes);
            moveRow<kPasses>(row, kPasses ? last[d] : 0, weights, passes);
            const double x = next.values[d];
            p0 += x * row[0], p1 += x * row[1], p2 += x * row[2], p3 += x * row[3];
            s0 += row[0] * row[0], s1 += row[1] * row[1], s2 += row[2] * row[2], s3 += row[3] * row[3];
        }
        Vector* p = reinterpret_cast<Vector*>(products);
        Vector* s = reinterpret_cast<Vector*>(squares);
        p[0] = p0, p[1] = p1, p[2] = p2, p[3] = p3;
        s[0] = s0, s[1] = s1, s[2] = s2, s[3] = s3;
    }
    const double nextLength = std::sqrt(next.squares);
    for (int u = 0; u < kLanes; ++u) {
        const bool comparable = next.squares != 0 && squares[u] != 0;
        out[u] = 1 - (comparable ? products[u] / (nextLength * std::sqrt(squares[u])) : kNoSimilarity);
    }
}

template <int kPasses>
SOMATIC_INLINE void pearson(double* group, int dims, const double* last, const double* const* weights, int passes,
                            const Profile& next, double* out) {
    alignas(64) double spread[kLanes], together[kLanes];
    {
        Vector m0{}, m1{}, m2{}, m3{};
        for (int d = 0; d < dims; ++d) {
            Vector* row = reinterpret_cast<Vector*>(group + size_t(d) * kLanes);
            moveRow<kPasses>(row, kPasses ? last[d] : 0, weights, passes);
            m0 += row[0], m1 += row[1], m2 += row[2], m3 += row[3];
        }
        const double count = dims;
        m0 /= count, m1 /= count, m2 /= count, m3 /= count;
        Vector s0{}, s1{}, s2{}, s3{}, c0{}, c1{}, c2{}, c3{};
        for (int d = 0; d < dims; ++d) {
            const Vector* row = reinterpret_cast<const Vector*>(group + size_t(d) * kLanes);
            const double x = next.values[d] - next.mean;
            const Vector d0 = row[0] - m0, d1 = row[1] - m1, d2 = row[2] - m2, d3 = row[3] - m3;
            s0 += d0 * d0, s1 += d1 * d1, s2 += d2 * d2, s3 += d3 * d3;
            c0 += x * d0, c1 += x * d1, c2 += x * d2, c3 += x * d3;
        }
        Vector* s = reinterpret_cast<Vector*>(spread);
        Vector* c = reinterpret_cast<Vector*>(together);
        s[0] = s0, s[1] = s1, s[2] = s2, s[3] = s3;
        c[0] = c0, c[1] = c1, c[2] = c2, c[3] = c3;
    }
    for (int u = 0; u < kLanes; ++u) {
        const double unitSpread = std::sqrt(spread[u] / dims);
        const bool comparable = next.spread != 0 && unitSpread != 0;
        out[u] = 1 - (comparable ? (together[u] / dims) / (next.spread * unitSpread) : kNoSimilarity);
    }
}

template <int kPasses>
SOMATIC_INLINE void compare(Metric metric, double* group, int dims, const double* last, const double* const* weights,
                            int passes, const Profile& next, double* out) {
    switch (metric) {
        case Metric::Euclid: return euclid<kPasses>(group, dims, last, weights, passes, next, out);
        case Metric::Cosine: return cosine<kPasses>(group, dims, last, weights, passes, next, out);
        case Metric::Pearson: return pearson<kPasses>(group, dims, last, weights, passes, next, out);
    }
}

// Updates one group if `passes` is above 0, compares its first `lanes` units
// with `next` and returns the smallest distance. A result above `limit` only
// says that no unit is within it, and `out` is then not filled in.
SOMATIC_FOR_EACH_CPU
double compareGroup(Metric metric, double* group, int dims, int lanes, const double* last, const double* const* weights,
                    int passes, const Profile& next, double limit, double* out) {
    if (passes == 1)
        compare<1>(metric, group, dims, last, weights, 1, next, out);
    else if (passes > 1)
        compare<-1>(metric, group, dims, last, weights, passes, next, out);
    else if (metric != Metric::Euclid)
        compare<0>(metric, group, dims, last, nullptr, 0, next, out);
    else if (!euclidWithin(limit, group, dims, next, out))
        return HUGE_VAL;
    double low = HUGE_VAL;
    for (int i = 0; i < lanes; ++i) low = out[i] < low ? out[i] : low;
    return low;
}

int firstEqual(const double* values, double wanted) {
    int i = 0;
    while (values[i] != wanted) ++i;
    return i;
}

int lanesInGroup(const LaneMap& map, int g) { return std::min(kLanes, map.units() - g * kLanes); }

}  // namespace

AlignedDoubles::AlignedDoubles(size_t count, double fill) : storage_(new double[count + 8]) {
    auto address = reinterpret_cast<std::uintptr_t>(storage_.get());
    data_ = storage_.get() + (64 - address % 64) % 64 / sizeof(double);
    std::fill(data_, data_ + count, fill);
}

LaneMap::LaneMap(int units, int dims)
    : units_(units), dims_(dims), groups_((units + kLanes - 1) / kLanes), values_(paddedUnits() * dims) {}

void LaneMap::setUnit(int unit, const double* values) {
    double* lane = group(unit / kLanes) + unit % kLanes;
    for (int d = 0; d < dims_; ++d) lane[size_t(d) * kLanes] = values[d];
}

void LaneMap::getUnit(int unit, double* values) const {
    const double* lane = group(unit / kLanes) + unit % kLanes;
    for (int d = 0; d < dims_; ++d) values[d] = lane[size_t(d) * kLanes];
}

PendingUpdate::PendingUpdate(const LaneMap& map) : paddedUnits_(map.paddedUnits()), passes_(map.groups()) {}

void PendingUpdate::add(int unit, double weight, int times) {
    while (static_cast<int>(weights_.size()) < times) weights_.emplace_back(paddedUnits_);
    for (int p = 0; p < times; ++p) weights_[p][unit] = weight;
    int& passes = passes_[unit / kLanes];
    passes = std::max(passes, times);
    touched_.push_back(unit);
}

void PendingUpdate::clear() {
    for (const int unit : touched_) {
        for (auto& pass : weights_) pass[unit] = 0;
        passes_[unit / kLanes] = 0;
    }
    touched_.clear();
}

Winner updateAndFindNearest(LaneMap& map, const double* last, const PendingUpdate& update, const double* next,
                            Metric metric, int likelyWinner) {
    const Profile profile = describe(next, map.dims(), metric);
    alignas(64) double distances[kLanes];
    std::vector<const double*> weights;
    Winner best{0, HUGE_VAL};
    // Starting with the group that is likely to win sets a tight limit early.
    const int likelyGroup = likelyWinner / kLanes;
    for (int i = -1; i < map.groups(); ++i) {
        if (i == likelyGroup) continue;
        const int g = i < 0 ? likelyGroup : i;
        const int passes = update.passes(g);
        weights.clear();
        for (int p = 0; p < passes; ++p) weights.push_back(update.weights(g, p));
        const double low = compareGroup(metric, map.group(g), map.dims(), lanesInGroup(map, g), last, weights.data(), passes,
                                        profile, best.distance, distances);
        if (low > best.distance || low == HUGE_VAL) continue;
        const int unit = g * kLanes + firstEqual(distances, low);
        if (low < best.distance || unit < best.unit) best = {unit, low};  // ties go to the lowest unit
    }
    if (best.distance == HUGE_VAL) throw Error("The map has values too large to compare");
    return best;
}

std::vector<Winner> findNearest(const LaneMap& map, const Matrix& matrix, Metric metric, int threads) {
    constexpr size_t kBatch = 64;
    std::vector<Winner> winners(matrix.rows(), Winner{0, HUGE_VAL});
    parallelFor((matrix.rows() + kBatch - 1) / kBatch, threads, [&](size_t batch) {
        const size_t begin = batch * kBatch, end = std::min(begin + kBatch, matrix.rows());
        std::vector<Profile> profiles;
        for (size_t i = begin; i < end; ++i) profiles.push_back(describe(matrix.row(i), matrix.dims, metric));
        alignas(64) double distances[kLanes];
        for (int g = 0; g < map.groups(); ++g) {
            double* group = const_cast<double*>(map.group(g));  // only read, as there are no passes
            for (size_t i = begin; i < end; ++i) {
                const double low = compareGroup(metric, group, map.dims(), lanesInGroup(map, g), nullptr, nullptr, 0,
                                                profiles[i - begin], winners[i].distance, distances);
                if (low < winners[i].distance) winners[i] = {g * kLanes + firstEqual(distances, low), low};
            }
        }
    });
    return winners;
}

}  // namespace somatic
