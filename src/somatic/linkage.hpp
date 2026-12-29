// Average-linkage (UPGMA) hierarchical clustering.
// Copyright (C) 2015 Camden Sinclair Jansen. GPL-3.0-or-later.
#pragma once

#include <string>
#include <vector>

#include "matrix.hpp"

namespace somatic {

// The tree as SOMatic stores it: leaves in drawing order, and after each leaf
// the height at which it joins the next one (0 after the last).
struct Tree {
    std::vector<int> leaves;
    std::vector<double> heights;
};

// `distances` is a full, symmetric count x count matrix. It is used as work space.
Tree averageLinkage(std::vector<double> distances, int count);

void saveTree(const Tree& tree, const std::string& path);
Tree loadTree(const std::string& path);

// Groups of leaves that join at or below `height`.
std::vector<std::vector<int>> cutTree(const Tree& tree, double height);

}  // namespace somatic
