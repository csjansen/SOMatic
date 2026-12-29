// The files that list what is on each unit: <prefix>_<row>_<column>.unit
// Copyright (C) 2015 Camden Sinclair Jansen. GPL-3.0-or-later.
#pragma once

#include <string>
#include <vector>

namespace somatic {

std::string unitPath(const std::string& prefix, int row, int col);

// The first column of a unit's file, usually gene names or regions.
std::vector<std::string> readUnitNames(const std::string& path);

// The names on every unit, row by row. `suffix` goes after ".unit".
std::vector<std::vector<std::string>> readAllUnits(const std::string& prefix, int rows, int cols,
                                                   const std::string& suffix = "");

}  // namespace somatic
