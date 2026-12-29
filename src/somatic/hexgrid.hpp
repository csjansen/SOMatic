// The map's shape: hexagons in offset rows, joined at the edges (a toroid).
// Copyright (C) 2015 Camden Sinclair Jansen. GPL-3.0-or-later.
#pragma once

#include <array>
#include <cstdint>
#include <vector>

namespace somatic {

// Where a unit's neighbours are depends only on whether its row is even or
// odd, so everything here is worked out once instead of at every step.
class HexGrid {
public:
    HexGrid(int rows, int cols);

    // A unit within some radius of a centre, as a step down and to the right.
    // `times` is above 1 when the hexagon is wider than the map: it then wraps
    // round and reaches the same unit again, and SOMatic updates it each time.
    struct Offset {
        int rowStep, colStep, times;
    };

    int rows() const { return rows_; }
    int cols() const { return cols_; }
    int units() const { return rows_ * cols_; }
    int startRadius() const { return startRadius_; }
    int maxDistance() const { return maxDistance_; }

    // Neighbours of a unit on an even (0) or odd (1) row, without the unit.
    const std::vector<Offset>& neighbours(int radius, int parity) const {
        return neighbours_[radius][parity];
    }

    int distance(int fromUnit, int toUnit) const {
        const int fromRow = fromUnit / cols_, toRow = toUnit / cols_;
        return distances_[distanceIndex(fromRow, fromUnit % cols_, toRow, toUnit % cols_)];
    }

    size_t distanceIndex(int fromRow, int fromCol, int toRow, int toCol) const {
        const size_t width = 2 * cols_ - 1, height = 2 * rows_ - 1;
        return ((fromRow & 1) * height + (toRow - fromRow + rows_ - 1)) * width + (toCol - fromCol + cols_ - 1);
    }

    // Raw table behind distance(), for the GPU.
    const std::vector<uint16_t>& distanceTable() const { return distances_; }

private:
    int rows_, cols_, startRadius_, maxDistance_ = 0;
    std::vector<uint16_t> distances_;
    std::vector<std::array<std::vector<Offset>, 2>> neighbours_;
};

// The six units that touch (row, col), in a fixed order.
std::array<int, 6> touchingUnits(int rows, int cols, int unit);

}  // namespace somatic
