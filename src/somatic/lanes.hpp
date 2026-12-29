// The inner loops of training and scoring.
//
// Units are stored 32 to a group, with the same sample of all 32 side by side.
// The processor then compares a profile with many units at once, while each
// unit's own sum is still added up in the original order. That is what keeps
// results identical to the original, down to the last bit.
// Copyright (C) 2015 Camden Sinclair Jansen. GPL-3.0-or-later.
#pragma once

#include <cstddef>
#include <memory>
#include <vector>

#include "matrix.hpp"
#include "metric.hpp"

namespace somatic {

constexpr int kLanes = 32;

// Heap memory that starts on a 64-byte boundary, as vector loads need.
class AlignedDoubles {
public:
    explicit AlignedDoubles(size_t count, double fill = 0);
    double* data() { return data_; }
    const double* data() const { return data_; }
    double& operator[](size_t i) { return data_[i]; }
    double operator[](size_t i) const { return data_[i]; }

private:
    std::unique_ptr<double[]> storage_;
    double* data_;
};

class LaneMap {
public:
    LaneMap(int units, int dims);

    int units() const { return units_; }
    int dims() const { return dims_; }
    int groups() const { return groups_; }
    size_t paddedUnits() const { return size_t(groups_) * kLanes; }

    double* group(int g) { return values_.data() + size_t(g) * dims_ * kLanes; }
    const double* group(int g) const { return values_.data() + size_t(g) * dims_ * kLanes; }

    void setUnit(int unit, const double* values);
    void getUnit(int unit, double* values) const;

private:
    int units_, dims_, groups_;
    AlignedDoubles values_;
};

struct Winner {
    int unit = 0;
    double distance = 0;
};

// Changes still to be made to the map: each unit moves towards the last
// profile by its weight, `passes` times over for units reached more than once.
class PendingUpdate {
public:
    explicit PendingUpdate(const LaneMap& map);
    void add(int unit, double weight, int times);
    void clear();

    int passes(int group) const { return passes_[group]; }
    const double* weights(int group, int pass) const { return weights_[pass].data() + size_t(group) * kLanes; }

private:
    size_t paddedUnits_;
    std::vector<int> passes_;
    std::vector<AlignedDoubles> weights_;
    std::vector<int> touched_;
};

// Moves the map towards `last`, and finds the unit nearest to `next`, in one
// walk through memory. A good guess for `likelyWinner` makes this faster but
// never changes the result.
Winner updateAndFindNearest(LaneMap& map, const double* last, const PendingUpdate& update,
                            const double* next, Metric metric, int likelyWinner);

// The nearest unit to each row of the matrix.
std::vector<Winner> findNearest(const LaneMap& map, const Matrix& matrix, Metric metric, int threads);

}  // namespace somatic
