// Trains self-organizing maps on a GPU through OpenCL.
//
// The OpenCL library is looked for when the program runs, not when it is
// built. SOMatic therefore builds and runs the same on computers without one.
// Copyright (C) 2015 Camden Sinclair Jansen. GPL-3.0-or-later.
#pragma once

#include <string>
#include <vector>

#include "trainer.hpp"

namespace somatic {

struct GpuOptions {
    int device = -1;  // an index into listOpenClDevices(), or -1 for the first GPU
    bool doublePrecision = true;
};

// One line per device. Throws an Error when there is no OpenCL library.
std::vector<std::string> listOpenClDevices();

// Trains all trials side by side with the same steps as trainOnCpu(). In
// double precision it also gives the same maps.
void trainOnOpenCl(const Matrix& data, const HexGrid& grid, const TrainOptions& options, const GpuOptions& gpu,
                   const TrialDone& done);

}  // namespace somatic
