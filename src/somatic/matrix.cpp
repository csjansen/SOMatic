#include "matrix.hpp"

#include <cmath>
#include <cstdio>
#include <iostream>

#include "text.hpp"

namespace somatic {

Matrix loadMatrix(const std::string& path, bool log2) {
    Matrix matrix;
    LineReader reader(path);
    std::string line;
    size_t lineNumber = 0, missing = 0;
    while (reader.next(line)) {
        ++lineNumber;
        if (line.size() < 2 || line[0] == '#') continue;
        const auto fields = splitView(line, '\t');
        const int dims = static_cast<int>(fields.size()) - 1;
        if (matrix.names.empty()) {
            if (dims < 1) throw Error(path + " has no tab-separated values on line " + std::to_string(lineNumber));
            matrix.dims = dims;
        } else if (dims != matrix.dims) {
            throw Error(path + " line " + std::to_string(lineNumber) + " has " + std::to_string(dims) +
                        " values, but the first row has " + std::to_string(matrix.dims));
        }
        matrix.names.emplace_back(fields[0]);
        for (int i = 1; i <= dims; ++i) {
            double value = 0;
            if (!parseNumber(fields[i], value)) {
                value = 0;
                ++missing;
            }
            if (log2) {
                if (value <= -1) throw Error(path + " line " + std::to_string(lineNumber) + " has a value of -1 or less, which -Log2 cannot use");
                value = std::log2(value + 1);
            }
            matrix.values.push_back(value);
        }
    }
    if (matrix.names.empty()) throw Error(path + " has no data rows");
    if (missing) std::cerr << "Warning: " << missing << " values in " << path << " are not numbers and count as 0\n";
    return matrix;
}

Som loadSom(const std::string& path, int cols) {
    Som som;
    som.cols = cols;
    LineReader reader(path);
    std::string line;
    int units = 0;
    while (reader.next(line)) {
        if (line.empty()) continue;
        if (line[0] == '#') {
            int fileRows = 0, fileCols = 0;
            if (std::sscanf(line.c_str(), "# %d rows %d cols", &fileRows, &fileCols) == 2) {
                if (som.cols == 0) som.cols = fileCols;
                if (som.cols != fileCols)
                    throw Error(path + " has " + std::to_string(fileCols) + " columns, not " + std::to_string(cols));
            }
            continue;
        }
        const auto fields = splitView(line, '\t');
        if (units == 0) som.dims = static_cast<int>(fields.size());
        if (static_cast<int>(fields.size()) != som.dims)
            throw Error(path + ": unit " + std::to_string(units) + " has the wrong number of values");
        for (const auto field : fields) {
            double value = 0;
            parseNumber(field, value);
            som.values.push_back(value);
        }
        ++units;
    }
    if (units == 0) throw Error(path + " has no units in it");
    if (som.cols < 1 || units % som.cols != 0)
        throw Error(path + " has " + std::to_string(units) + " units, which does not fit " + std::to_string(som.cols) + " columns");
    som.rows = units / som.cols;
    return som;
}

void saveSom(const Som& som, const std::string& path) {
    auto file = openForWriting(path);
    file << "# " << som.rows << " rows\t" << som.cols << " cols\t" << som.dims << " dimensions\ttoroid topology\n";
    std::string line;
    char number[400];
    for (int unit = 0; unit < som.units(); ++unit) {
        line.clear();
        for (int i = 0; i < som.dims; ++i) {
            if (i) line += '\t';
            line.append(number, std::snprintf(number, sizeof number, "%.5f", som.unit(unit)[i]));
        }
        file << line << '\n';
    }
}

}  // namespace somatic
