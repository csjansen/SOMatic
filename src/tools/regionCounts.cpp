// regionCounts: counts the reads in each partition of the genome, as RPKM.
// Copyright (C) 2015 Camden Sinclair Jansen. GPL-3.0-or-later.
#include <algorithm>
#include <cmath>
#include <iostream>
#include <mutex>
#include <set>
#include <unordered_map>

#include "../somatic/args.hpp"
#include "../somatic/genome.hpp"
#include "../somatic/parallel.hpp"

using namespace somatic;

static const char* kUsage =
    "Usage: ./regionCounts [options] -RawDataFile <raw sam file list location> -Partitions <partition file>"
    " -Output <output file location>\n"
    "Options: <default>\n"
    "-Log2: Log2(x+1) scale RPKM\n"
    "-Threads: Number of processor threads to use. <all>\n"
    "Counts are also kept in temp_<name of the sam file>, so that a run that stopped can go on.\n";

namespace {

struct Partitions {
    std::vector<std::string> chroms;  // in the order they first appear
    std::vector<std::vector<Region>> regions;
    std::unordered_map<std::string, size_t> chromIndex;
};

Partitions readPartitions(const std::string& path) {
    Partitions partitions;
    LineReader reader(path);
    for (std::string line; reader.next(line);) {
        Region region;
        if (line.empty() || line[0] == '#' || !parseRegion(line, region)) continue;
        const auto [entry, isNew] = partitions.chromIndex.emplace(region.chrom, partitions.chroms.size());
        if (isNew) {
            partitions.chroms.push_back(region.chrom);
            partitions.regions.emplace_back();
        }
        partitions.regions[entry->second].push_back(region);
    }
    if (partitions.chroms.empty()) throw Error(path + " has no partitions");
    return partitions;
}

struct Counts {
    long long reads = 0;  // on the partitions' chromosomes
    std::vector<std::vector<int>> perRegion;
};

// The partition that a read lies in, or -1. Partitions must be in order.
int findPartition(const std::vector<Region>& regions, int start, int stop) {
    int first = 0, last = int(regions.size()) - 1;
    while (first <= last) {
        const int middle = (first + last) / 2;
        const Region& region = regions[middle];
        const bool startInRead = region.start > start && region.start < stop;
        const bool stopInRead = region.stop > start && region.stop < stop;
        const bool readInside = region.start < start && region.stop > stop;
        if (startInRead || stopInRead || readInside) return middle;
        if (region.stop > start) last = middle - 1;
        else first = middle + 1;
    }
    return -1;
}

Counts countReads(const std::string& path, const Partitions& partitions) {
    Counts counts;
    for (const auto& regions : partitions.regions) counts.perRegion.emplace_back(regions.size());
    LineReader reader(path);
    for (std::string line; reader.next(line);) {
        if (line.empty() || line[0] == '@') continue;
        const auto fields = splitView(line, '\t');
        if (fields.size() < 10) continue;
        const auto chrom = partitions.chromIndex.find(std::string(fields[2]));
        if (chrom == partitions.chromIndex.end()) continue;
        const int start = int(parseInteger(fields[3], "a read's position in " + path));
        const int found = findPartition(partitions.regions[chrom->second], start, start + int(fields[9].size()));
        ++counts.reads;
        if (found != -1) ++counts.perRegion[chrom->second][found];
    }
    return counts;
}

// The first line of a saved file holds the number of reads. Files that don't
// have it, or that belong to other partitions, are counted again.
bool loadCounts(const std::string& path, const Partitions& partitions, Counts& counts) {
    if (!std::ifstream(path)) return false;
    LineReader reader(path);
    std::string line;
    if (!reader.next(line) || line.rfind("#reads\t", 0) != 0) return false;
    counts.reads = parseInteger(std::string_view(line).substr(7), "a number of reads");
    counts.perRegion.clear();
    for (const auto& regions : partitions.regions) {
        if (!reader.next(line)) return false;
        const auto fields = splitView(line, '\t');
        if (fields.size() != regions.size()) return false;
        std::vector<int> row;
        for (const auto field : fields) row.push_back(int(parseInteger(field, "a count")));
        counts.perRegion.push_back(std::move(row));
    }
    return true;
}

void saveCounts(const std::string& path, const Counts& counts) {
    auto file = openForWriting(path);
    file << "#reads\t" << counts.reads << '\n';
    for (const auto& row : counts.perRegion)
        for (size_t i = 0; i < row.size(); ++i) file << row[i] << (i + 1 == row.size() ? '\n' : '\t');
}

}  // namespace

int main(int argc, char** argv) {
    return runTool(argc, kUsage, [&] {
        const Args args(argc, argv, {"-RawDataFile", "-Partitions", "-Output", "-Threads"}, {"-Log2"});
        const Partitions partitions = readPartitions(args.required("-Partitions"));

        std::vector<std::string> samples, saved;
        std::set<std::string> names;
        LineReader list(args.required("-RawDataFile"));
        for (std::string path; list.next(path);) {
            if (path.empty()) continue;
            std::string name = "temp_" + path.substr(path.rfind('/') + 1);
            // Two folders can hold files with the same name.
            for (int copy = 2; !names.insert(name).second; ++copy) name = "temp_" + std::to_string(copy) + '_' + path.substr(path.rfind('/') + 1);
            samples.push_back(path);
            saved.push_back(name);
        }
        if (samples.empty()) throw Error("The list of sam files is empty");

        std::vector<Counts> counts(samples.size());
        std::mutex lock;
        parallelFor(samples.size(), args.threads(), [&](size_t i) {
            const bool resumed = loadCounts(saved[i], partitions, counts[i]);
            if (!resumed) {
                counts[i] = countReads(samples[i], partitions);
                saveCounts(saved[i], counts[i]);
            }
            std::lock_guard<std::mutex> hold(lock);
            std::cout << samples[i] << '\t' << counts[i].reads << " reads" << (resumed ? " (from " + saved[i] + ")" : "") << std::endl;
        });

        auto file = openForWriting(args.required("-Output"));
        for (size_t chrom = 0; chrom < partitions.chroms.size(); ++chrom)
            for (size_t k = 0; k < partitions.regions[chrom].size(); ++k) {
                const Region& region = partitions.regions[chrom][k];
                file << formatRegion(region);
                for (const Counts& sample : counts) {
                    double rpkm = 0;
                    if (region.stop != region.start && sample.reads != 0)
                        rpkm = double(sample.perRegion[chrom][k]) / (double(region.stop - region.start) / 1000.0 * (sample.reads / 1000000.0));
                    file << '\t' << (args.has("-Log2") ? std::log2(rpkm + 1) : rpkm);
                }
                file << '\n';
            }
    });
}
