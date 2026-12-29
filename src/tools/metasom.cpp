// metasom: groups the units of a SOM into metaclusters.
// Copyright (C) 2015 Camden Sinclair Jansen. GPL-3.0-or-later.
#include <ctime>
#include <iostream>

#include "../somatic/args.hpp"
#include "../somatic/metacluster.hpp"
#include "../somatic/parallel.hpp"

using namespace somatic;

static const char* kUsage =
    "Usage: ./metasom [options] -SOMFile <SOM File Location> -Outfile <Output File Location>\n"
    "Options: <default>\n"
    "-Rows: Number of rows for your SOM. <from the SOM file>\n"
    "-Cols: Number of columns for your SOM. <from the SOM file>\n"
    "-Metaclusters: Number of metaclusters to start with. <20>\n"
    "-MetaclustersEnd: Number of metaclusters to end with. <20>\n"
    "-Trials: Number of trials for each number of metaclusters. The best one is kept. <20>\n"
    "-Dimensionality: Effective number of dimensions in your sample set. <the number of samples>\n"
    "-DistanceMetric: Distance metric to use. [Euclid,Pearson,Cosine] <Euclid>\n"
    "-KMeansRounds: Rounds of k-means that place each trial's centres. SOMatic has always done 1."
    " 0 goes on until nothing changes. <1>\n"
    "-Seed: Set seed. The same seed gives the same metaclusters. <the time>\n"
    "-Threads: Number of processor threads to use. <all>\n";

int main(int argc, char** argv) {
    return runTool(argc, kUsage, [&] {
        // -genePrefix is still accepted, but the unit files were never used.
        const Args args(argc, argv,
                        {"-SOMFile", "-Outfile", "-Rows", "-Cols", "-Metaclusters", "-MetaclustersEnd", "-Trials",
                         "-Dimensionality", "-DistanceMetric", "-KMeansRounds", "-Seed", "-Threads", "-genePrefix"});
        const Metric metric = parseMetric(args.text("-DistanceMetric", "Euclid"));
        const Som som = loadSom(args.required("-SOMFile"), args.number("-Cols", 0));
        if (args.has("-Rows") && args.number("-Rows", 0) != som.rows)
            throw Error("The SOM has " + std::to_string(som.rows) + " rows, not " + args.text("-Rows"));
        const int from = args.positive("-Metaclusters", 20), to = args.positive("-MetaclustersEnd", std::max(from, 20));
        if (to < from) throw Error("-MetaclustersEnd is lower than -Metaclusters");
        const int trials = args.positive("-Trials", 20);
        const int dimensionality = args.number("-Dimensionality", -1);
        const int rounds = args.number("-KMeansRounds", 1);
        if (rounds < 0) throw Error("-KMeansRounds must be 0 or more");
        const long long chosenSeed = args.number("-Seed", -1LL);
        const uint32_t seed = uint32_t(chosenSeed == -1 ? std::time(nullptr) : chosenSeed);
        std::cout << "Seed: " << seed << std::endl;

        std::vector<Metaclustering> results(size_t(to - from + 1) * trials);
        parallelFor(results.size(), args.threads(), [&](size_t job) {
            results[job] = metacluster(som, from + int(job / trials), dimensionality, metric, rounds,
                                       seed + uint32_t(job));
        });

        size_t best = 0;
        for (size_t first = 0; first < results.size(); first += trials) {
            size_t bestHere = first;
            for (size_t job = first; job < first + trials; ++job)
                if (results[job].score < results[bestHere].score) bestHere = job;
            std::cout << "Cluster Num: " << from + int(first / trials) << "\tAIC: " << results[bestHere].score << '\n';
            if (results[bestHere].score < results[best].score) best = bestHere;
        }

        auto file = openForWriting(args.required("-Outfile"));
        file << "# Cluster Number: " << from + int(best / trials) << '\n';
        const auto& cluster = results[best].cluster;
        for (int unit = 0; unit < som.units(); ++unit)
            file << unit / som.cols << '\t' << unit % som.cols << '\t' << cluster[unit] << '\n';
    });
}
