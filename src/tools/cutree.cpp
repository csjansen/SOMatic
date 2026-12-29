// cutree: cuts the tree of samples to estimate how many really differ.
// Copyright (C) 2015 Camden Sinclair Jansen. GPL-3.0-or-later.
#include <algorithm>
#include <iostream>

#include "../somatic/args.hpp"
#include "../somatic/linkage.hpp"

using namespace somatic;

static const char* kUsage =
    "Usage: ./cutree [options] -ClusterFile <Cluster file location> -SampleList <Sample list used in SOM creation>"
    " -Output <Output File Location>\n"
    "Options: <default>\n"
    "-CutLevel: % of max height to make cut at. <70>\n";

int main(int argc, char** argv) {
    return runTool(argc, kUsage, [&] {
        const Args args(argc, argv, {"-ClusterFile", "-SampleList", "-Output", "-CutLevel"});
        const Tree tree = loadTree(args.required("-ClusterFile"));
        std::vector<std::string> samples;
        LineReader reader(args.required("-SampleList"));
        for (std::string line; reader.next(line);)
            if (!line.empty()) samples.push_back(line);

        double top = 0;
        for (const double height : tree.heights) top = std::max(top, height);
        const double limit = top * args.number("-CutLevel", 70.0) / 100;
        std::cout << "Limit: " << limit << std::endl;
        const auto groups = cutTree(tree, limit);
        std::cout << "Dimensionality: " << groups.size() << std::endl;

        auto file = openForWriting(args.required("-Output"));
        file << "#\t" << groups.size() << '\n';
        for (const auto& group : groups) {
            for (const int sample : group) {
                if (sample < 0 || sample >= int(samples.size())) throw Error("The sample list is shorter than the tree");
                file << samples[sample] << '\n';
            }
            file << '\n';
        }
    });
}
