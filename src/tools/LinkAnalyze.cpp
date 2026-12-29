// LinkAnalyze: lists the genes and regions that each pair of metaclusters shares.
// Copyright (C) 2015 Camden Sinclair Jansen. GPL-3.0-or-later.
#include <algorithm>
#include <cstdlib>
#include <iostream>
#include <unordered_map>
#include <unordered_set>

#include "../somatic/args.hpp"
#include "../somatic/genome.hpp"

using namespace somatic;

static const char* kUsage =
    "Usage: ./LinkAnalyze [options] -FusionFile <Output from LinkUnits> -FusionClusterFile <Output from LinkMeta>"
    " -ClusterNum1 <Number of metaclusters in SOM 1> -ClusterNum2 <Number of metaclusters in SOM 2>"
    " -OutputPrefix <Output folder>\n"
    "Options:\n"
    "-Fuse: Join regions of the same pair that are at most 5 bases apart.\n";

namespace {

// Keeps the first of each value, in order.
class UniqueList {
public:
    void add(const std::string& value) {
        if (known_.insert(value).second) values_.push_back(value);
    }
    bool has(const std::string& value) const { return known_.count(value) > 0; }
    std::vector<std::string>& values() { return values_; }

private:
    std::vector<std::string> values_;
    std::unordered_set<std::string> known_;
};

struct Links {
    std::vector<std::string> genes, regions;
};

// Joins region k with later ones that touch it, and removes those.
Region fuse(std::vector<std::string>& regions, size_t k, Region region) {
    constexpr int kGap = 5;
    for (size_t m = k + 1; m < regions.size();) {
        Region other;
        if (parseRegion(regions[m], other) && other.chrom == region.chrom) {
            const bool below = std::abs(region.start - other.stop) <= kGap, above = std::abs(region.stop - other.start) <= kGap;
            if (below || above) {
                if (below) region.start = other.start;
                else region.stop = other.stop;
                regions.erase(regions.begin() + m);
                m = k + 1;  // it may touch an earlier one now
                continue;
            }
        }
        ++m;
    }
    return region;
}

using Table = std::vector<std::vector<size_t>>;

// Puts the largest value first, then the largest that shares neither its row
// nor its column, and so on. Rows and columns that are left keep their order.
void writeSorted(const Table& table, const std::string& path) {
    const int rows = int(table.size()), cols = int(table[0].size());
    std::vector<int> rowOrder, colOrder;
    std::vector<char> rowUsed(rows), colUsed(cols);
    for (int n = 0; n < std::min(rows, cols); ++n) {
        int bestRow = -1, bestCol = -1;
        for (int r = 0; r < rows; ++r)
            for (int c = 0; c < cols; ++c)
                if (!rowUsed[r] && !colUsed[c] && (bestRow == -1 || table[r][c] > table[bestRow][bestCol])) bestRow = r, bestCol = c;
        rowUsed[bestRow] = colUsed[bestCol] = 1;
        rowOrder.push_back(bestRow);
        colOrder.push_back(bestCol);
    }
    for (int r = 0; r < rows; ++r)
        if (!rowUsed[r]) rowOrder.push_back(r);
    for (int c = 0; c < cols; ++c)
        if (!colUsed[c]) colOrder.push_back(c);

    auto file = openForWriting(path);
    for (const int c : colOrder) file << '\t' << c;
    file << '\n';
    for (const int r : rowOrder) {
        file << r;
        for (const int c : colOrder) file << '\t' << table[r][c];
        file << '\n';
    }
}

void writeTable(const Table& table, const std::string& path) {
    auto file = openForWriting(path);
    for (const auto& row : table)
        for (size_t c = 0; c < row.size(); ++c) file << row[c] << (c + 1 == row.size() ? '\n' : '\t');
}

}  // namespace

int main(int argc, char** argv) {
    return runTool(argc, kUsage, [&] {
        // The SOMs' sizes are still accepted, but the files already hold them.
        const Args args(argc, argv,
                        {"-FusionFile", "-FusionClusterFile", "-ClusterNum1", "-ClusterNum2", "-OutputPrefix", "-Row1", "-Col1",
                         "-Row2", "-Col2"},
                        {"-Fuse"});
        const int count1 = args.requiredPositive("-ClusterNum1"), count2 = args.requiredPositive("-ClusterNum2");
        const std::string folder = args.required("-OutputPrefix") + '/';

        std::unordered_map<std::string, Links> linksOf;                       // pair of units -> what links them
        std::unordered_map<std::string, std::vector<std::string>> genesNear;  // region -> genes
        LineReader linkReader(args.required("-FusionFile"));
        for (std::string line; linkReader.next(line);) {
            const auto fields = split(line, '\t');
            for (size_t i = 2; i + 2 < fields.size();) {
                Links& links = linksOf[fields[0] + '\t' + fields[1] + '\t' + fields[i] + '\t' + fields[i + 1]];
                const size_t end = i + 3 + 2 * size_t(parseInteger(fields[i + 2], "a number of links"));
                if (end > fields.size()) throw Error("The file from LinkUnits is cut short");
                for (i += 3; i < end; i += 2) {
                    links.genes.push_back(fields[i]);
                    links.regions.push_back(fields[i + 1]);
                    genesNear[fields[i + 1]].push_back(fields[i]);
                }
            }
        }

        std::vector<std::vector<std::string>> pairs(size_t(count1) * count2);  // pair of metaclusters -> pairs of units
        LineReader pairReader(args.required("-FusionClusterFile"));
        for (std::string line; pairReader.next(line);) {
            const auto fields = split(line, '\t');
            if (fields.size() < 6) continue;
            const auto cluster1 = parseInteger(fields[4], "a metacluster"), cluster2 = parseInteger(fields[5], "a metacluster");
            if (cluster1 < 0 || cluster1 >= count1 || cluster2 < 0 || cluster2 >= count2)
                throw Error("The file from LinkMeta has metaclusters outside -ClusterNum1 and -ClusterNum2");
            pairs[cluster1 * count2 + cluster2].push_back(fields[0] + '\t' + fields[1] + '\t' + fields[2] + '\t' + fields[3]);
        }

        Table geneCounts(count1, std::vector<size_t>(count2)), regionCounts = geneCounts;
        auto track = openForWriting(folder + "SOMFusionTrack.bed");
        track << "track name=SOMFusion description=\"SOM Fusion Regions/Metaclusters\" visibility=2\n";
        for (int i = 0; i < count1; ++i)
            for (int j = 0; j < count2; ++j) {
                UniqueList genes, regions;
                for (const auto& units : pairs[size_t(i) * count2 + j]) {
                    const auto found = linksOf.find(units);
                    if (found == linksOf.end()) continue;
                    for (const auto& gene : found->second.genes) genes.add(gene);
                    for (const auto& region : found->second.regions) regions.add(region);
                }
                const std::string name = std::to_string(i) + '_' + std::to_string(j);
                auto geneFile = openForWriting(folder + "Genes_" + name);
                for (const auto& gene : genes.values()) geneFile << gene << '\n';

                auto regionFile = openForWriting(folder + "Regions_" + name), comboFile = openForWriting(folder + "Combo_" + name);
                auto& list = regions.values();
                for (size_t k = 0; k < list.size(); ++k) {
                    Region region;
                    if (!parseRegion(list[k], region)) continue;
                    if (args.has("-Fuse")) region = fuse(list, k, region);
                    const std::string bed = region.chrom + '\t' + std::to_string(region.start) + '\t' + std::to_string(region.stop);
                    regionFile << bed << '\n';
                    for (const auto& gene : genesNear[list[k]]) {
                        if (!genes.has(gene)) continue;
                        comboFile << bed << '\t' << gene << '\n';
                        track << bed << '\t' << name << '\n';
                    }
                }
                geneCounts[i][j] = genes.values().size();
                regionCounts[i][j] = list.size();
            }
        writeTable(geneCounts, folder + "GeneTotal.txt");
        writeTable(regionCounts, folder + "RegionTotal.txt");
        writeSorted(geneCounts, folder + "GenesConfus.txt");
        writeSorted(regionCounts, folder + "RegionsConfus.txt");
        std::cout << "Wrote " << size_t(count1) * count2 << " pairs of metaclusters" << std::endl;
    });
}
