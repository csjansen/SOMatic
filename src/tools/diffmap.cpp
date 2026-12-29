// diffmap: the difference between the average maps of two groups of samples.
// Copyright (C) 2015 Camden Sinclair Jansen. GPL-3.0-or-later.
#include <cmath>
#include <iostream>

#include "../somatic/args.hpp"

using namespace somatic;

static const char* kUsage =
    "Usage: ./diffmap <list of maps, without .map> <list of maps to subtract> <Output File Location> <0 or 1>\n"
    "The last value is 1 for the log2 ratio, or 0 for the difference.\n";

using Map = std::vector<std::vector<double>>;

static Map averageMap(const std::string& listFile) {
    Map total;
    int count = 0;
    LineReader list(listFile);
    for (std::string name; list.next(name);) {
        if (name.empty()) continue;
        LineReader file(name + ".map");
        size_t row = 0;
        for (std::string line; file.next(line); ++row) {
            const auto fields = splitView(line, '\t');
            if (count == 0) total.emplace_back(fields.size());
            if (row >= total.size() || fields.size() != total[row].size()) throw Error(name + ".map has a different size");
            for (size_t col = 0; col < fields.size(); ++col) {
                double value = 0;
                parseNumber(fields[col], value);
                total[row][col] += value;
            }
        }
        if (row != total.size()) throw Error(name + ".map has a different size");
        ++count;
    }
    if (count == 0) throw Error(listFile + " lists no maps");
    for (auto& row : total)
        for (double& value : row) value /= count;
    return total;
}

int main(int argc, char** argv) {
    return runTool(argc, kUsage, [&] {
        if (argc != 5) throw Error("diffmap takes four values. Run it without any to see them");
        const Map first = averageMap(argv[1]), second = averageMap(argv[2]);
        const bool ratio = parseInteger(argv[4], "the last value") != 0;
        if (first.size() != second.size() || first[0].size() != second[0].size()) throw Error("The two groups have maps of different sizes");
        auto file = openForWriting(argv[3]);
        for (size_t row = 0; row < first.size(); ++row) {
            for (size_t col = 0; col < first[row].size(); ++col) {
                const double a = first[row][col], b = second[row][col];
                if (col) file << '\t';
                file << (ratio ? std::log((a + .01) / (b + .01)) / std::log(2) : a - b);
            }
            file << '\n';
        }
    });
}
