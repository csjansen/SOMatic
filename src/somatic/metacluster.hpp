// Groups a map's units into metaclusters whose units all touch.
// Copyright (C) 2015 Camden Sinclair Jansen. GPL-3.0-or-later.
#pragma once

#include <cstdint>
#include <vector>

#include "matrix.hpp"
#include "metric.hpp"

namespace somatic {

struct Metaclustering {
    std::vector<int> cluster;  // one number per unit
    float score = 0;           // AIC; lower is better
};

// One trial: `rounds` rounds of k-means from random units (0 for as many as it
// takes until nothing changes), then each cluster grows out from the
// unit nearest to its centre until the map is full. `dimensionality` sets the
// penalty per cluster; -1 uses the number of samples.
Metaclustering metacluster(const Som& som, int clusters, int dimensionality, Metric metric, int rounds,
                           uint32_t seed);

}  // namespace somatic
