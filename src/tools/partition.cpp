// partition: cuts the genome at the start of each peak.
// Copyright (C) 2015 Camden Sinclair Jansen. GPL-3.0-or-later.
#include <algorithm>
#include <iostream>
#include <unordered_map>

#include "../somatic/args.hpp"
#include "../somatic/genome.hpp"

using namespace somatic;

static const char* kUsage =
    "Usage: ./partition [options] -PeakDataFile <peak file list location> -Output <output file location>\n"
    "Options: <default>\n"
    "-MinFeature: Size of smallest partition. <200>\n";

int main(int argc, char** argv) {
    return runTool(argc, kUsage, [&] {
        const Args args(argc, argv, {"-PeakDataFile", "-Output", "-MinFeature"});
        const int minimum = args.number("-MinFeature", 200);

        std::vector<std::string> chroms;  // in the order they first appear
        std::unordered_map<std::string, std::vector<int>> starts;
        LineReader list(args.required("-PeakDataFile"));
        for (std::string path; list.next(path);) {
            if (path.empty()) continue;
            LineReader peaks(path);
            for (std::string line; peaks.next(line);) {
                if (line.empty() || line[0] == '#') continue;
                const auto fields = splitView(line, '\t');
                if (fields.size() < 3) continue;
                const std::string chrom(fields[0]);
                if (!starts.count(chrom)) chroms.push_back(chrom);
                starts[chrom].push_back(int(parseInteger(fields[1], "a peak's start in " + path)));
            }
        }

        auto file = openForWriting(args.required("-Output"));
        size_t count = 0;
        for (const auto& chrom : chroms) {
            auto& positions = starts[chrom];
            std::sort(positions.begin(), positions.end());
            int from = 0;
            for (const int start : positions) {
                if (start - from <= minimum) continue;
                file << formatRegion({chrom, from, start - 1}) << '\n';
                from = start;
                ++count;
            }
        }
        std::cout << count << " partitions" << std::endl;
    });
}
