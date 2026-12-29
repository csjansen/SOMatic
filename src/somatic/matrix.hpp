// Training matrices and trained maps.
// Copyright (C) 2015 Camden Sinclair Jansen. GPL-3.0-or-later.
#pragma once

#include <string>
#include <vector>

namespace somatic {

// One row per gene or region, one column per sample.
struct Matrix {
    std::vector<std::string> names;
    int dims = 0;
    std::vector<double> values;

    size_t rows() const { return names.size(); }
    const double* row(size_t i) const { return values.data() + i * dims; }
};

// Skips blank lines and lines that start with #. With log2, stores log2(x+1).
Matrix loadMatrix(const std::string& path, bool log2);

// A trained map: rows x cols units, each with one value per sample.
struct Som {
    int rows = 0, cols = 0, dims = 0;
    std::vector<double> values;

    int units() const { return rows * cols; }
    const double* unit(int index) const { return values.data() + size_t(index) * dims; }
    double* unit(int index) { return values.data() + size_t(index) * dims; }
};

// `cols` of 0 means "use the number in the file's first line".
Som loadSom(const std::string& path, int cols);
void saveSom(const Som& som, const std::string& path);

}  // namespace somatic
