// LinkMeta: adds both units' metaclusters to each link from LinkUnits.
// Copyright (C) 2015 Camden Sinclair Jansen. GPL-3.0-or-later.
#include <iostream>
#include <map>

#include "../somatic/args.hpp"

using namespace somatic;

static const char* kUsage =
    "Usage: ./LinkMeta -FusionFile <Output from LinkUnits> -ClusterFile1 <MetaCluster file from SOM1>"
    " -ClusterFile2 <MetaCluster file from SOM2> -Output <Output File Location>\n";

// Row and column, as written in the file -> metacluster.
using Clusters = std::map<std::pair<std::string, std::string>, std::string>;

static Clusters readClusters(const std::string& path) {
    Clusters clusters;
    LineReader reader(path);
    for (std::string line; reader.next(line);) {
        if (line.empty() || line[0] == '#') continue;
        const auto fields = split(line, '\t');
        if (fields.size() < 3) throw Error(path + " needs a row, a column and a cluster on each line");
        clusters.insert({{fields[0], fields[1]}, fields[2]});
    }
    return clusters;
}

int main(int argc, char** argv) {
    return runTool(argc, kUsage, [&] {
        const Args args(argc, argv, {"-FusionFile", "-ClusterFile1", "-ClusterFile2", "-Output"});
        const Clusters first = readClusters(args.required("-ClusterFile1")), second = readClusters(args.required("-ClusterFile2"));
        const auto clusterOf = [](const Clusters& clusters, const std::string& row, const std::string& col) {
            const auto found = clusters.find({row, col});
            return found == clusters.end() ? std::string("-1") : found->second;
        };
        auto file = openForWriting(args.required("-Output"));
        LineReader reader(args.required("-FusionFile"));
        for (std::string line; reader.next(line);) {
            const auto fields = split(line, '\t');
            // row, column, then for each linked unit: row, column, count and
            // that many gene and region pairs. The last two fields are totals.
            for (size_t i = 2; i + 2 < fields.size(); i += 3 + 2 * parseInteger(fields[i + 2], "a number of links"))
                file << fields[0] << '\t' << fields[1] << '\t' << fields[i] << '\t' << fields[i + 1] << '\t'
                     << clusterOf(first, fields[0], fields[1]) << '\t' << clusterOf(second, fields[i], fields[i + 1]) << '\n';
        }
    });
}
