// Trains self-organizing maps.
// Copyright (C) 2015 Camden Sinclair Jansen. GPL-3.0-or-later.
#pragma once

#include <cmath>
#include <cstdint>
#include <functional>
#include <vector>

#include "hexgrid.hpp"
#include "matrix.hpp"
#include "metric.hpp"
#include "random.hpp"

namespace somatic {

struct TrainOptions {
    int trials = 3;
    int64_t timesteps = 0;
    float learningRate = 0.2f;
    uint32_t seed = 1;
    Metric metric = Metric::Euclid;
    int threads = 1;
};

struct Trial {
    Som som;
    double score = 0;  // mean distance per row and sample; lower is better
};

// Called with each finished trial's number, in any order but one at a time.
using TrialDone = std::function<void(int trial, Trial&&)>;

// How far and how wide each step reaches. Both backends use this.
class Schedule {
public:
    Schedule(const TrainOptions& options, const HexGrid& grid);

    struct Step {
        double rate;
        int radius;
    };
    Step at(int64_t step) const {
        const double decay = std::exp(step * multiplier_);
        return {learningRate_ * decay, int(startRadius_ * decay)};
    }

    // How much of the rate a unit at each distance gets.
    const std::vector<double>& falloff() const { return falloff_; }

private:
    double learningRate_, multiplier_;
    int startRadius_;
    std::vector<double> falloff_;
};

// The rows a trial starts from and the order it is shown them in. A trial
// trains on half of the rows, as SOMatic always has.
struct TrialPlan {
    std::vector<int> start;
    std::vector<int> order;
};
TrialPlan planTrial(const TrainOptions& options, size_t rows, int units, int trial);

double meanScore(const std::vector<double>& distances, int dims);

void trainOnCpu(const Matrix& data, const HexGrid& grid, const TrainOptions& options, const TrialDone& done);

}  // namespace somatic
