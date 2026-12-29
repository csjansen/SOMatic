// scoresom: puts every row of a matrix on its nearest unit.
// Copyright (C) 2015 Camden Sinclair Jansen. GPL-3.0-or-later.
#include <cmath>
#include <iostream>
#include <vector>

#include "../somatic/args.hpp"
#include "../somatic/lanes.hpp"

using namespace somatic;

static const char* kUsage =
    "Usage: ./scoresom [options] -TrainingMatrix <Training Matrix File Location> -SOMFile <SOM File Location>"
    " -ScoreFile <Output Score File Location>\n"
    "Options: <default>\n"
    "-col: Number of columns in the SOM. <from the SOM file>\n"
    "-Log2: Log2(x+1) correct data. Use it if you trained with it.\n"
    "-DistanceMetric: Distance metric to use. [Euclid,Pearson,Cosine] <Euclid>\n"
    "-Threads: Number of processor threads to use. <all>\n";

int main(int argc, char** argv) {
    return runTool(argc, kUsage, [&] {
        const Args args(argc, argv, {"-TrainingMatrix", "-SOMFile", "-ScoreFile", "-col", "-DistanceMetric", "-Threads"},
                        {"-Log2"});
        const Metric metric = parseMetric(args.text("-DistanceMetric", "Euclid"));
        const Som som = loadSom(args.required("-SOMFile"), args.number("-col", 0));
        const Matrix data = loadMatrix(args.required("-TrainingMatrix"), args.has("-Log2"));
        if (som.dims != data.dims)
            throw Error("The SOM has " + std::to_string(som.dims) + " samples and the matrix has " + std::to_string(data.dims));

        LaneMap map(som.units(), som.dims);
        for (int unit = 0; unit < som.units(); ++unit) map.setUnit(unit, som.unit(unit));
        const auto winners = findNearest(map, data, metric, args.threads());
        std::vector<std::vector<size_t>> members(som.units());
        for (size_t i = 0; i < winners.size(); ++i) members[winners[i].unit].push_back(i);

        auto file = openForWriting(args.required("-ScoreFile"));
        double total = 0;
        for (int unit = 0; unit < som.units(); ++unit) {
            file << "unit\t" << unit / som.cols << ',' << unit % som.cols;
            for (int d = 0; d < som.dims; ++d) file << '\t' << som.unit(unit)[d];
            file << '\n';
            for (const size_t i : members[unit]) {
                // The format has five significant digits from the first row on.
                file.precision(5);
                const double distance = winners[i].distance;
                const double score = metric == Metric::Euclid ? std::sqrt(distance) / data.dims : distance;
                file << score << '\t' << data.names[i];
                for (int d = 0; d < data.dims; ++d) file << '\t' << data.row(i)[d];
                file << '\t' << distance / data.dims << '\n';
                total += score;
            }
        }
        std::cout << "Total score: " << total / double(data.rows()) << std::endl;
    });
}
