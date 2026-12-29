#include "opencl_trainer.hpp"

#include <algorithm>
#include <iostream>
#include <sstream>
#include <type_traits>

#include "opencl_api.hpp"


namespace somatic {
namespace {

const char* const kKernels =
#include "kernels.cl.inc"
    ;

constexpr size_t kGroup = 64;        // units per work-group
constexpr size_t kScoreBatch = 4096;  // rows scored at a time

// Arrays that the GPU sees, as double or as float.
template <typename Real>
std::vector<Real> converted(const std::vector<double>& values) {
    return {values.begin(), values.end()};
}

template <typename Real>
class GpuTrainer {
public:
    GpuTrainer(cl::Device device, const Matrix& data, const HexGrid& grid, const TrainOptions& options)
        : data_(data), grid_(grid), options_(options), schedule_(options, grid), context_(device),
          units_(grid.units()), dims_(data.dims), trainingRows_(data.rows() / 2),
          groups_((units_ + kGroup - 1) / kGroup) {
        if (device.maxWorkGroupSize() < kGroup) throw Error("This GPU cannot run groups of " + std::to_string(kGroup) + " work-items");
        std::ostringstream flags;
        flags << "-DUNITS=" << units_ << " -DROWS=" << grid.rows() << " -DCOLS=" << grid.cols() << " -DDIMS=" << dims_
              << " -DTRAINING_ROWS=" << trainingRows_ << " -DGROUP=" << kGroup << " -DGROUPS=" << groups_
              << " -DMETRIC=" << int(options.metric) << " -DBATCH=" << kScoreBatch;
        if (std::is_same<Real, double>::value) flags << " -DDOUBLE";
        context_.build(kKernels, flags.str());
        rows_ = context_.upload(converted<Real>(data.values));
        falloff_ = context_.upload(converted<Real>(schedule_.falloff()));
        hexDistance_ = context_.upload(grid.distanceTable());
        for (int radius = 0; radius <= grid.startRadius(); ++radius) {
            std::vector<uint16_t> times(2 * units_);
            for (int parity = 0; parity < 2; ++parity)
                for (const auto& offset : grid.neighbours(radius, parity))
                    times[parity * units_ + offset.rowStep * grid.cols() + offset.colStep] = uint16_t(offset.times);
            times_.push_back(context_.upload(times));
        }
    }

    // As many trials as fit in the GPU's memory next to the data.
    int trialsAtOnce() const {
        const uint64_t map = uint64_t(units_) * dims_ * sizeof(Real);
        const uint64_t data = data_.values.size() * sizeof(Real);
        const uint64_t memory = context_.device().memory() / 10 * 9;
        const uint64_t free = memory > data ? memory - data : 0;
        const uint64_t fits = std::min(free, uint64_t(context_.device().maxAllocation())) / map;
        if (fits < 1) throw Error("The data and one map do not fit in the GPU's memory. Try -Precision float");
        return int(std::min<uint64_t>(fits, options_.trials));
    }

    void run(int firstTrial, int trials, const TrialDone& done) {
        std::vector<Real> start(size_t(trials) * units_ * dims_);
        std::vector<int> order;
        for (int t = 0; t < trials; ++t) {
            const TrialPlan plan = planTrial(options_, data_.rows(), units_, firstTrial + t);
            order.insert(order.end(), plan.order.begin(), plan.order.end());
            for (int unit = 0; unit < units_; ++unit)
                for (int d = 0; d < dims_; ++d)
                    start[(size_t(t) * dims_ + d) * units_ + unit] = Real(data_.row(plan.start[unit])[d]);
        }
        cl::Buffer map = context_.upload(start);
        train(map, context_.upload(order), trials);
        const auto distances = score(map, trials);
        context_.download(map, start);
        for (int t = 0; t < trials; ++t) {
            Trial trial{{grid_.rows(), grid_.cols(), dims_, std::vector<double>(size_t(units_) * dims_)},
                        meanScore(distances[t], dims_)};
            for (int unit = 0; unit < units_; ++unit)
                for (int d = 0; d < dims_; ++d)
                    trial.som.unit(unit)[d] = start[(size_t(t) * dims_ + d) * units_ + unit];
            done(firstTrial + t, std::move(trial));
        }
    }

private:
    const Matrix& data_;
    const HexGrid& grid_;
    const TrainOptions& options_;
    Schedule schedule_;
    cl::Context context_;
    int units_, dims_;
    size_t trainingRows_;
    int groups_;
    cl::Buffer rows_, falloff_, hexDistance_;
    std::vector<cl::Buffer> times_;

    void train(cl::Buffer& map, const cl::Buffer& order, int trials) {
        const cl::Buffer winner = context_.upload(std::vector<int>(trials));
        const cl::Buffer groupDistance = context_.upload(std::vector<Real>(size_t(trials) * groups_));
        const cl::Buffer groupUnit = context_.upload(std::vector<int>(size_t(trials) * groups_));
        cl::Kernel step = context_.kernel("trainStep"), pick = context_.kernel("pickWinner");
        pick.setAll(groupDistance, groupUnit, winner);

        // Pass -1 only compares; it finds the winner for the first row.
        for (int64_t i = -1; i < options_.timesteps; ++i) {
            const Schedule::Step now = schedule_.at(std::max<int64_t>(i, 0));
            const int last = int(std::max<int64_t>(i, 0) % int64_t(trainingRows_));
            const int next = int((i + 1) % int64_t(trainingRows_));
            step.setAll(map, rows_, order, winner, times_[now.radius], hexDistance_, falloff_, groupDistance, groupUnit,
                        cl::Local{kGroup * sizeof(Real)}, Real(now.rate), last, next, int(i >= 0));
            context_.run(step, {size_t(groups_) * kGroup, size_t(trials)}, {kGroup, 1});
            context_.run(pick, {size_t(trials)}, {});
            // Drivers queue work without limit, so wait for it now and then.
            if (i % 1024 == 1023) context_.finish();
            else if (i % 64 == 63) context_.flush();
        }
        context_.finish();
    }

    std::vector<std::vector<double>> score(const cl::Buffer& map, int trials) {
        std::vector<std::vector<double>> distances(trials, std::vector<double>(data_.rows()));
        std::vector<Real> batch(kScoreBatch * dims_), nearest(kScoreBatch * trials);
        cl::Buffer batchBuffer = context_.upload(batch), nearestBuffer = context_.upload(nearest);
        cl::Kernel kernel = context_.kernel("score");
        kernel.setAll(map, batchBuffer, nearestBuffer);
        for (size_t begin = 0; begin < data_.rows(); begin += kScoreBatch) {
            const size_t count = std::min(kScoreBatch, data_.rows() - begin);
            for (size_t i = 0; i < count; ++i)
                for (int d = 0; d < dims_; ++d) batch[size_t(d) * kScoreBatch + i] = Real(data_.row(begin + i)[d]);
            context_.overwrite(batchBuffer, batch);
            context_.run(kernel, {count, size_t(trials)}, {});
            context_.download(nearestBuffer, nearest);
            for (int t = 0; t < trials; ++t)
                for (size_t i = 0; i < count; ++i) distances[t][begin + i] = nearest[t * kScoreBatch + i];
        }
        return distances;
    }
};

template <typename Real>
void trainWith(const cl::Device& device, const Matrix& data, const HexGrid& grid, const TrainOptions& options,
               const TrialDone& done) {
    GpuTrainer<Real> trainer(device, data, grid, options);
    const int together = trainer.trialsAtOnce();
    for (int first = 0; first < options.trials; first += together)
        trainer.run(first, std::min(together, options.trials - first), done);
}

}  // namespace

std::vector<std::string> listOpenClDevices() {
    std::vector<std::string> lines;
    for (const auto& device : cl::devices())
        lines.push_back(std::to_string(lines.size()) + ": " + device.name() + (device.isGpu() ? " (GPU" : " (not a GPU") +
                        (device.hasDoubles() ? ")" : ", float only)"));
    return lines;
}

void trainOnOpenCl(const Matrix& data, const HexGrid& grid, const TrainOptions& options, const GpuOptions& gpu,
                   const TrialDone& done) {
    const auto devices = cl::devices();
    int chosen = gpu.device;
    if (chosen == -1) {
        const auto found = std::find_if(devices.begin(), devices.end(), [](const cl::Device& d) { return d.isGpu(); });
        if (found == devices.end()) throw Error("No GPU found. Leave out -Device gpu to train on the processor");
        chosen = int(found - devices.begin());
    }
    if (chosen < 0 || chosen >= int(devices.size())) throw Error("There is no device number " + std::to_string(chosen) + ". See -ListDevices");
    const cl::Device& device = devices[chosen];
    if (gpu.doublePrecision && !device.hasDoubles())
        throw Error(device.name() + " has no double precision. Add -Precision float");
    std::cout << "Training on " << device.name() << std::endl;
    if (gpu.doublePrecision)
        trainWith<double>(device, data, grid, options, done);
    else
        trainWith<float>(device, data, grid, options, done);
}

}  // namespace somatic
