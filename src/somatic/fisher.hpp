// Fisher's exact test.
// Copyright (C) 2015 Camden Sinclair Jansen. GPL-3.0-or-later.
#pragma once

#include <algorithm>
#include <cmath>

namespace somatic {

// The chance of drawing `hits` or more marked items in `drawn` draws without
// replacement from `total` items, of which `marked` are marked.
inline double hypergeometricUpperTail(int hits, int drawn, int marked, int total) {
    const int lowest = std::max(0, drawn + marked - total), highest = std::min(drawn, marked);
    if (hits <= lowest) return 1;
    if (hits > highest) return 0;
    const auto logChoose = [](double n, double k) { return std::lgamma(n + 1) - std::lgamma(k + 1) - std::lgamma(n - k + 1); };
    double term = std::exp(logChoose(marked, hits) + logChoose(total - marked, drawn - hits) - logChoose(total, drawn));
    double sum = 0;
    for (int k = hits; k <= highest && term > sum * 1e-17; ++k) {
        sum += term;
        term *= double(marked - k) * (drawn - k) / (double(k + 1) * (double(total) - marked - drawn + k + 1));
    }
    return std::min(sum, 1.0);
}

}  // namespace somatic
