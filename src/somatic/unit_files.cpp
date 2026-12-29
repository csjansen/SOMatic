#include "unit_files.hpp"

#include "text.hpp"

namespace somatic {

std::string unitPath(const std::string& prefix, int row, int col) {
    return prefix + '_' + std::to_string(row) + '_' + std::to_string(col) + ".unit";
}

std::vector<std::string> readUnitNames(const std::string& path) {
    std::vector<std::string> names;
    LineReader reader(path);
    for (std::string line; reader.next(line);)
        if (!line.empty()) names.push_back(line.substr(0, line.find('\t')));
    return names;
}

std::vector<std::vector<std::string>> readAllUnits(const std::string& prefix, int rows, int cols,
                                                   const std::string& suffix) {
    std::vector<std::vector<std::string>> units;
    for (int row = 0; row < rows; ++row)
        for (int col = 0; col < cols; ++col) units.push_back(readUnitNames(unitPath(prefix, row, col) + suffix));
    return units;
}

}  // namespace somatic
