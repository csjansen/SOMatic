// mapsom: writes one map file per sample, and their sum.
// Copyright (C) 2015 Camden Sinclair Jansen. GPL-3.0-or-later.
#include <iostream>

#include "../somatic/args.hpp"
#include "../somatic/matrix.hpp"

using namespace somatic;

static const char* kUsage =
    "Usage: ./mapsom [options] -SampleList <Sample List File Location> -SOMFile <SOM File Location>"
    " -Prefix <Output Map File Prefix>\n"
    "Options: <default>\n"
    "-col: Number of columns in the SOM. <from the SOM file>\n";

static void writeMap(const std::string& path, const std::vector<double>& values, int cols) {
    auto file = openForWriting(path);
    for (size_t i = 0; i < values.size(); ++i) file << values[i] << (int(i % cols) == cols - 1 ? '\n' : '\t');
}

int main(int argc, char** argv) {
    return runTool(argc, kUsage, [&] {
        const Args args(argc, argv, {"-SampleList", "-SOMFile", "-Prefix", "-col"});
        const Som som = loadSom(args.required("-SOMFile"), args.number("-col", 0));
        const std::string prefix = args.required("-Prefix");
        std::vector<std::string> samples;
        LineReader reader(args.required("-SampleList"));
        for (std::string line; reader.next(line);)
            if (!line.empty()) samples.push_back(line);
        if (int(samples.size()) != som.dims)
            throw Error("The sample list has " + std::to_string(samples.size()) + " names, but the SOM has " +
                        std::to_string(som.dims) + " samples");

        std::vector<double> values(som.units()), total(som.units());
        for (int d = 0; d < som.dims; ++d) {
            for (int unit = 0; unit < som.units(); ++unit) total[unit] += values[unit] = som.unit(unit)[d];
            writeMap(prefix + samples[d] + ".map", values, som.cols);
        }
        writeMap(prefix + "summery.map", total, som.cols);  // the website looks for this spelling
        std::cout << "Wrote " << samples.size() << " maps and their sum" << std::endl;
    });
}
