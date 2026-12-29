// The random numbers that SOMatic has always used on Linux, one stream per
// trial. The original called srand() and rand() from several threads at once,
// so a seed did not give the same map twice.
// Copyright (C) 2015 Camden Sinclair Jansen. GPL-3.0-or-later.
#pragma once

#include <array>
#include <cstdint>
#include <utility>
#include <vector>

namespace somatic {

// Same sequence as glibc's srand(seed); rand().
class Random {
public:
    explicit Random(uint32_t seed) {
        int32_t value = static_cast<int32_t>(seed == 0 ? 1 : seed);
        state_[0] = static_cast<uint32_t>(value);
        for (int i = 1; i < kLong; ++i) {
            const int64_t high = value / 127773, low = value % 127773;
            int64_t next = 16807 * low - 2836 * high;
            if (next < 0) next += 2147483647;
            value = static_cast<int32_t>(next);
            state_[i] = static_cast<uint32_t>(value);
        }
        for (int i = 0; i < 10 * kLong; ++i) next();
    }

    int next() {
        state_[front_] += state_[back_];
        const uint32_t result = state_[front_] >> 1;
        front_ = (front_ + 1) % kLong;
        back_ = (back_ + 1) % kLong;
        return static_cast<int>(result);
    }

    // A number from 0 to count - 1.
    int below(int count) { return next() % count; }

    // Same order as libstdc++'s std::random_shuffle, which C++17 removed.
    template <typename T>
    void shuffle(std::vector<T>& items) {
        for (size_t i = 1; i < items.size(); ++i) {
            const size_t j = static_cast<size_t>(next()) % (i + 1);
            if (i != j) std::swap(items[i], items[j]);
        }
    }

private:
    static constexpr int kLong = 31, kShort = 3;
    std::array<uint32_t, kLong> state_{};
    int front_ = kShort, back_ = 0;
};

}  // namespace somatic
