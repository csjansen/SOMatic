// cluster: hierarchical clustering of a SOM's units and of its samples.
// Copyright (C) 2015 Camden Sinclair Jansen. GPL-3.0-or-later.
#include <cmath>
#include <iostream>

#include "../somatic/args.hpp"
#include "../somatic/linkage.hpp"
#include "../somatic/metric.hpp"
#include "../somatic/parallel.hpp"

using namespace somatic;

static const char* kUsage =
    "Usage: ./cluster [options] -SOMFile <SOM File Location> -Clusters1 <Output file with clusters on SOM units>"
    " -Clusters2 <Output file with clusters on samples>\n"
    "Options: <default>\n"
    "-Col: Number of columns in the SOM. <from the SOM file>\n"
    "-NoNormalize: Do not divide each unit by its mean first.\n"
    "-DistanceMetric: Distance between units. Samples always use Euclid. [Euclid,Pearson,Cosine] <Euclid>\n"
    "-Threads: Number of processor threads to use. <all>\n";

namespace {

double profileDistance(const double* a, const double* b, int dims, Metric metric) {
    if (metric == Metric::Euclid) {
        double total = 0;
        for (int d = 0; d < dims; ++d) total += (a[d] - b[d]) * (a[d] - b[d]);
        return std::sqrt(total / dims);
    }
    double meanA = 0, meanB = 0;
    if (metric == Metric::Pearson) {
        for (int d = 0; d < dims; ++d) meanA += a[d], meanB += b[d];
        meanA /= dims, meanB /= dims;
    }
    double spreadA = 0, spreadB = 0, together = 0;
    for (int d = 0; d < dims; ++d) {
        spreadA += (a[d] - meanA) * (a[d] - meanA);
        spreadB += (b[d] - meanB) * (b[d] - meanB);
        together += (a[d] - meanA) * (b[d] - meanB);
    }
    if (spreadA == 0 || spreadB == 0) return 1 - kNoSimilarity;
    return 1 - (together / dims) / (std::sqrt(spreadA / dims) * std::sqrt(spreadB / dims));
}

// Fills both halves of a count x count matrix.
template <typename Distance>
std::vector<double> allDistances(int count, int threads, Distance distance) {
    std::vector<double> values(size_t(count) * count);
    parallelFor(count, threads, [&](size_t a) {
        for (int b = int(a) + 1; b < count; ++b)
            values[a * count + b] = values[size_t(b) * count + a] = distance(int(a), b);
    });
    return values;
}

}  // namespace

int main(int argc, char** argv) {
    return runTool(argc, kUsage, [&] {
        const Args args(argc, argv, {"-SOMFile", "-Clusters1", "-Clusters2", "-Col", "-DistanceMetric", "-Threads"},
                        {"-NoNormalize"});
        const Metric metric = parseMetric(args.text("-DistanceMetric", "Euclid"));
        Som som = loadSom(args.required("-SOMFile"), args.number("-Col", 0));
        if (!args.has("-NoNormalize")) {
            for (int unit = 0; unit < som.units(); ++unit) {
                double mean = 0;
                for (int d = 0; d < som.dims; ++d) mean += som.unit(unit)[d];
                mean /= som.dims;
                if (mean == 0) continue;
                for (int d = 0; d < som.dims; ++d) som.unit(unit)[d] /= mean;
            }
        }

        std::cout << "Clustering on Units" << std::endl;
        saveTree(averageLinkage(allDistances(som.units(), args.threads(),
                                             [&](int a, int b) { return profileDistance(som.unit(a), som.unit(b), som.dims, metric); }),
                                som.units()),
                 args.required("-Clusters1"));

        std::cout << "Clustering on Profiles" << std::endl;
        saveTree(averageLinkage(allDistances(som.dims, args.threads(),
                                             [&](int a, int b) {
                                                 double total = 0;
                                                 for (int unit = 0; unit < som.units(); ++unit) {
                                                     const double gap = som.unit(unit)[a] - som.unit(unit)[b];
                                                     total += gap * gap;
                                                 }
                                                 return std::sqrt(total);
                                             }),
                                som.dims),
                 args.required("-Clusters2"));
    });
}
