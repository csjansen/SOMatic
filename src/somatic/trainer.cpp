#include "trainer.hpp"

#include <algorithm>
#include <mutex>
#include <numeric>

#include "lanes.hpp"
#include "parallel.hpp"

namespace somatic {

Schedule::Schedule(const TrainOptions& options, const HexGrid& grid)
    : learningRate_(options.learningRate),
      multiplier_(-1 * std::log(grid.startRadius()) / float(options.timesteps)),
      startRadius_(grid.startRadius()) {
    const double width = double(startRadius_ + 1) * (startRadius_ + 1);
    for (int distance = 0; distance <= grid.maxDistance(); ++distance)
        falloff_.push_back(std::exp(-0.5 * (double(distance) * distance) / width));
}

TrialPlan planTrial(const TrainOptions& options, size_t rows, int units, int trial) {
    if (rows < size_t(units))
        throw Error("The matrix has " + std::to_string(rows) + " rows, fewer than the map's " +
                    std::to_string(units) + " units. Use a smaller map");
    Random random(options.seed + uint32_t(trial));
    std::vector<int> order(rows);
    std::iota(order.begin(), order.end(), 0);
    random.shuffle(order);
    TrialPlan plan;
    plan.start.assign(order.begin(), order.begin() + units);
    random.shuffle(order);
    order.resize(rows / 2);
    plan.order = std::move(order);
    return plan;
}

double meanScore(const std::vector<double>& distances, int dims) {
    double total = 0;
    for (const double distance : distances) total += distance;
    return total / double(distances.size()) / dims;
}

namespace {

Trial runTrial(const Matrix& data, const HexGrid& grid, const TrainOptions& options, const Schedule& schedule,
               int trial, int scoringThreads) {
    const TrialPlan plan = planTrial(options, data.rows(), grid.units(), trial);
    LaneMap map(grid.units(), data.dims);
    for (int unit = 0; unit < grid.units(); ++unit) map.setUnit(unit, data.row(plan.start[unit]));

    PendingUpdate update(map);
    const auto& falloff = schedule.falloff();
    std::vector<int> winners(plan.order.size());  // each row's winner the last time it was shown
    const double* shown = data.row(plan.order[0]);
    int winner = updateAndFindNearest(map, shown, update, shown, options.metric, 0).unit;
    winners[0] = winner;

    for (int64_t step = 0; step < options.timesteps; ++step) {
        const auto [rate, radius] = schedule.at(step);
        const int row = winner / grid.cols(), col = winner % grid.cols();
        update.clear();
        update.add(winner, rate, 1);
        for (const auto& offset : grid.neighbours(radius, row & 1)) {
            int toRow = row + offset.rowStep, toCol = col + offset.colStep;
            if (toRow >= grid.rows()) toRow -= grid.rows();
            if (toCol >= grid.cols()) toCol -= grid.cols();
            const int distance = grid.distanceTable()[grid.distanceIndex(row, col, toRow, toCol)];
            update.add(toRow * grid.cols() + toCol, float(rate * falloff[distance]), offset.times);
        }
        const size_t position = size_t(step + 1) % plan.order.size();
        const double* next = data.row(plan.order[position]);
        winner = updateAndFindNearest(map, shown, update, next, options.metric, winners[position]).unit;
        winners[position] = winner;
        shown = next;
    }

    std::vector<double> distances;
    for (const auto& nearest : findNearest(map, data, options.metric, scoringThreads))
        distances.push_back(nearest.distance);
    Trial result{{grid.rows(), grid.cols(), data.dims, std::vector<double>(size_t(grid.units()) * data.dims)},
                 meanScore(distances, data.dims)};
    for (int unit = 0; unit < grid.units(); ++unit) map.getUnit(unit, result.som.unit(unit));
    return result;
}

}  // namespace

void trainOnCpu(const Matrix& data, const HexGrid& grid, const TrainOptions& options, const TrialDone& done) {
    const Schedule schedule(options, grid);
    const int scoringThreads = std::max(1, options.threads / options.trials);
    std::mutex lock;
    parallelFor(options.trials, options.threads, [&](size_t trial) {
        Trial result = runTrial(data, grid, options, schedule, int(trial), scoringThreads);
        std::lock_guard<std::mutex> hold(lock);
        done(int(trial), std::move(result));
    });
}

}  // namespace somatic
