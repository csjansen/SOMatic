// trainsom: trains a self-organizing map.
// Copyright (C) 2015 Camden Sinclair Jansen. GPL-3.0-or-later.
#include <algorithm>
#include <ctime>
#include <iostream>

#include "../somatic/args.hpp"
#include "../somatic/opencl_trainer.hpp"
#include "../somatic/trainer.hpp"

using namespace somatic;

static const char* kUsage =
    "Usage: ./trainsom [options] -TrainingMatrix <Training Matrix File Location> -SOMFile <Output File Location>\n"
    "Options: <default>\n"
    "-Rows: Number of rows for your SOM. <20>\n"
    "-Cols: Number of columns for your SOM. <30>\n"
    "-Trials: Number of maps to train. The best one is kept. <3>\n"
    "-Epochs: Number of times each trial goes through its half of the rows. <100>\n"
    "-Timesteps: Number of rows to show in total, instead of -Epochs.\n"
    "-Seed: Set seed for random initialization. The same seed gives the same map. <the time>\n"
    "-LearningRate: Set learning rate. <.2>\n"
    "-Log2: Log2(x+1) correct data.\n"
    "-DistanceMetric: Distance metric to use. [Euclid,Pearson,Cosine] <Euclid>\n"
    "-Threads: Number of processor threads to use. <all>\n"
    "-Device: Where to train. gpu needs an OpenCL driver, which comes with most graphics drivers. [cpu,gpu] <cpu>\n"
    "-Precision: Number format on the GPU. double gives the CPU's result; float is faster. [double,float] <double>\n"
    "-GPU: Which device in the list from -ListDevices to use. <the first GPU>\n"
    "-ListDevices: Show the OpenCL devices on this computer and stop.\n";

int main(int argc, char** argv) {
    return runTool(argc, kUsage, [&] {
        const Args args(argc, argv,
                        {"-TrainingMatrix", "-SOMFile", "-Rows", "-Cols", "-Trials", "-Epochs", "-Timesteps", "-Topology",
                         "-Seed", "-LearningRate", "-DistanceMetric", "-Threads", "-Device", "-Precision", "-GPU"},
                        {"-Log2", "-ListDevices"});
        if (args.has("-ListDevices")) {
            for (const auto& device : listOpenClDevices()) std::cout << device << '\n';
            return;
        }
        if (args.text("-Topology", "toroid") != "toroid") throw Error("Only the toroid topology is supported");
        const std::string device = args.text("-Device", "cpu");
        if (device != "cpu" && device != "gpu") throw Error("-Device must be cpu or gpu");
        const std::string precision = args.text("-Precision", "double");
        if (precision != "double" && precision != "float") throw Error("-Precision must be double or float");

        const HexGrid grid(args.positive("-Rows", 20), args.positive("-Cols", 30));
        TrainOptions options;
        options.trials = args.positive("-Trials", 3);
        options.learningRate = args.number("-LearningRate", 0.2f);
        options.metric = parseMetric(args.text("-DistanceMetric", "Euclid"));
        options.threads = args.threads();
        const long long seed = args.number("-Seed", -1LL);
        options.seed = uint32_t(seed == -1 ? std::time(nullptr) : seed);
        const std::string somFile = args.required("-SOMFile");

        const std::string matrixFile = args.required("-TrainingMatrix");
        std::cout << "Reading File: " << matrixFile << std::endl;
        const Matrix data = loadMatrix(matrixFile, args.has("-Log2"));
        options.timesteps = args.has("-Timesteps") ? args.number("-Timesteps", int64_t(0))
                                                   : args.positive("-Epochs", 100) * int64_t(data.rows()) / 2;
        if (options.timesteps < 1) throw Error("-Timesteps must be 1 or more");
        std::cout << "Training Matrix lines: " << data.rows() << "\nTraining Matrix data cols: " << data.dims
                  << "\nTimesteps: " << options.timesteps << "\nSeed: " << options.seed << std::endl;

        // Trials finish in any order, so ties go to the lowest number.
        Trial best;
        int bestTrial = -1;
        const TrialDone keepBest = [&](int trial, Trial&& result) {
            std::cout << "Trial " << trial << " score = " << result.score << std::endl;
            const bool better = bestTrial == -1 || result.score < best.score ||
                                (result.score == best.score && trial < bestTrial);
            if (better) {
                best = std::move(result);
                bestTrial = trial;
            }
        };
        if (device == "gpu")
            trainOnOpenCl(data, grid, options, {args.number("-GPU", -1), precision == "double"}, keepBest);
        else
            trainOnCpu(data, grid, options, keepBest);

        saveSom(best.som, somFile);
        std::cout << "Best Score = " << best.score << std::endl;
    });
}
