#include "hexgrid.hpp"

#include <algorithm>
#include <cstdlib>

#include "text.hpp"

namespace somatic {
namespace {

int wrap(int value, int size) {
    value %= size;
    return value < 0 ? value + size : value;
}

int floorHalf(int value) { return (value - (std::abs(value) % 2)) / 2; }

// Steps between two units, going round the edge when that is shorter.
int wrappedDistance(int row1, int col1, int row2, int col2, int rows, int cols) {
    if (2 * std::abs(row1 - row2) >= rows) (row1 < row2 ? row1 : row2) += rows;
    if (2 * std::abs(col1 - col2) >= cols) (col1 < col2 ? col1 : col2) += cols;
    const int x = (col1 - row1 / 2) - (col2 - row2 / 2);
    const int z = row1 - row2;
    return (std::abs(x) + std::abs(x + z) + std::abs(z)) / 2;
}

}  // namespace

HexGrid::HexGrid(int rows, int cols)
    : rows_(rows), cols_(cols), startRadius_(std::max(rows, cols) / 2) {
    if (rows < 2 || cols < 2) throw Error("A map needs at least 2 rows and 2 columns");
    if (rows > 20000 || cols > 20000) throw Error("A map can have at most 20000 rows or columns");

    distances_.assign(size_t(2) * (2 * rows - 1) * (2 * cols - 1), 0);
    for (int fromRow = 0; fromRow < rows; ++fromRow)
        for (int toRow = 0; toRow < rows; ++toRow)
            for (int step = 1 - cols; step < cols; ++step) {
                const int fromCol = step < 0 ? -step : 0;
                const int distance = wrappedDistance(fromRow, fromCol, toRow, fromCol + step, rows, cols);
                distances_[distanceIndex(fromRow, fromCol, toRow, fromCol + step)] = static_cast<uint16_t>(distance);
                maxDistance_ = std::max(maxDistance_, distance);
            }

    neighbours_.resize(startRadius_ + 1);
    std::vector<int> times(units());
    for (int radius = 0; radius <= startRadius_; ++radius)
        for (int parity = 0; parity < 2; ++parity) {
            std::fill(times.begin(), times.end(), 0);
            for (int i = -radius; i <= radius; ++i)
                for (int j = std::max(-radius, -i - radius); j <= std::min(radius, radius - i); ++j) {
                    const int rowStep = -i - j;
                    const int colStep = i + floorHalf(parity + rowStep);
                    ++times[wrap(rowStep, rows) * cols + wrap(colStep, cols)];
                }
            auto& list = neighbours_[radius][parity];
            for (int unit = 1; unit < units(); ++unit)
                if (times[unit]) list.push_back({unit / cols, unit % cols, times[unit]});
        }
}

std::array<int, 6> touchingUnits(int rows, int cols, int unit) {
    const int row = unit / cols, col = unit % cols;
    const int shift = row % 2;  // odd rows sit half a unit to the right
    const int up = wrap(row - 1, rows) * cols, down = wrap(row + 1, rows) * cols, here = row * cols;
    const int left = wrap(col - 1 + shift, cols), right = wrap(col + shift, cols);
    return {up + left, up + right, here + wrap(col - 1, cols), here + wrap(col + 1, cols), down + left, down + right};
}

}  // namespace somatic
