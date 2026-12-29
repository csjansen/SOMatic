// How far apart two profiles are.
// Copyright (C) 2015 Camden Sinclair Jansen. GPL-3.0-or-later.
#pragma once

#include <string>

#include "text.hpp"

namespace somatic {

enum class Metric { Euclid = 0, Cosine = 1, Pearson = 2 };

inline Metric parseMetric(const std::string& name) {
    if (name == "Euclid") return Metric::Euclid;
    if (name == "Cosine") return Metric::Cosine;
    if (name == "Pearson") return Metric::Pearson;
    throw Error("Unknown distance metric \"" + name + "\". Choose Euclid, Pearson or Cosine");
}

// A profile that is all zeros has no direction, and a flat one has no
// correlation. SOMatic counts either as the opposite of everything
// (similarity -1), so it never wins over a unit that can be compared.
constexpr double kNoSimilarity = -1;

}  // namespace somatic
