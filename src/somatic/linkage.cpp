#include "linkage.hpp"

#include <algorithm>
#include <limits>

#include "text.hpp"

namespace somatic {

// Each cluster remembers its nearest later cluster, so a merge only has to
// look again at the clusters whose nearest one has gone. The original compared
// all pairs of all members after every merge.
//
// Clusters are ordered by when they were made. On equal distances the earliest
// pair wins, as in the original.
Tree averageLinkage(std::vector<double> sums, int count) {
    constexpr double kFar = std::numeric_limits<double>::infinity();
    // sums[a * count + b] is the total distance between members of a and b.
    const auto sum = [&](int a, int b) -> double& { return sums[size_t(a) * count + b]; };

    std::vector<Tree> trees(count);
    std::vector<int> size(count, 1);
    std::vector<int> active(count);  // matrix rows in use, oldest cluster first
    std::vector<int> nearest(count, -1);
    std::vector<double> nearestDistance(count, kFar);
    for (int i = 0; i < count; ++i) {
        trees[i].leaves = {i};
        active[i] = i;
    }
    const auto average = [&](int a, int b) { return sum(a, b) / (double(size[a]) * size[b]); };
    const auto findNearest = [&](size_t position) {
        const int a = active[position];
        nearest[a] = -1;
        nearestDistance[a] = kFar;
        for (size_t p = position + 1; p < active.size(); ++p) {
            const double distance = average(a, active[p]);
            if (distance < nearestDistance[a] || nearest[a] == -1) {
                nearestDistance[a] = distance;
                nearest[a] = active[p];
            }
        }
    };
    for (size_t position = 0; position < active.size(); ++position) findNearest(position);

    while (active.size() > 1) {
        int first = active[0];
        for (size_t p = 1; p + 1 < active.size(); ++p)
            if (nearestDistance[active[p]] < nearestDistance[first]) first = active[p];
        const int second = nearest[first];
        const double height = nearestDistance[first];

        trees[first].heights.push_back(height);
        trees[first].leaves.insert(trees[first].leaves.end(), trees[second].leaves.begin(), trees[second].leaves.end());
        trees[first].heights.insert(trees[first].heights.end(), trees[second].heights.begin(), trees[second].heights.end());
        trees[second] = {};
        for (const int other : active) sum(first, other) = sum(other, first) = sum(first, other) + sum(second, other);
        size[first] += size[second];

        // The merged cluster is the newest one, so it moves to the end.
        active.erase(std::find(active.begin(), active.end(), second));
        active.erase(std::find(active.begin(), active.end(), first));
        active.push_back(first);
        nearest[first] = -1;
        nearestDistance[first] = kFar;
        for (size_t p = 0; p + 1 < active.size(); ++p) {
            const int cluster = active[p];
            if (nearest[cluster] == first || nearest[cluster] == second) {
                findNearest(p);
            } else if (average(cluster, first) < nearestDistance[cluster]) {
                nearestDistance[cluster] = average(cluster, first);
                nearest[cluster] = first;
            }
        }
    }
    if (count == 0) return {};
    Tree tree = std::move(trees[active[0]]);
    tree.heights.push_back(0);
    return tree;
}

void saveTree(const Tree& tree, const std::string& path) {
    auto file = openForWriting(path);
    for (size_t i = 0; i < tree.leaves.size(); ++i) file << tree.leaves[i] << '\t' << tree.heights[i] << '\n';
}

Tree loadTree(const std::string& path) {
    Tree tree;
    LineReader reader(path);
    std::string line;
    while (reader.next(line)) {
        const auto fields = splitView(line, '\t');
        double height = 0;
        if (fields.size() < 2 || !parseNumber(fields[1], height)) throw Error(path + " is not a cluster file");
        tree.leaves.push_back(int(parseInteger(fields[0], "a cluster position")));
        tree.heights.push_back(height);
    }
    return tree;
}

std::vector<std::vector<int>> cutTree(const Tree& tree, double height) {
    std::vector<std::vector<int>> groups;
    for (size_t i = 0; i < tree.leaves.size(); ++i) {
        if (i == 0 || tree.heights[i - 1] > height) groups.emplace_back();
        groups.back().push_back(tree.leaves[i]);
    }
    return groups;
}

}  // namespace somatic
