// Runs independent jobs on a fixed number of threads.
// Copyright (C) 2015 Camden Sinclair Jansen. GPL-3.0-or-later.
#pragma once

#include <algorithm>
#include <atomic>
#include <cstddef>
#include <exception>
#include <mutex>
#include <thread>
#include <vector>

namespace somatic {

template <typename Job>
void parallelFor(size_t jobs, int threads, Job job) {
    const size_t workers = std::min<size_t>(std::max(threads, 1), jobs);
    if (workers <= 1) {
        for (size_t i = 0; i < jobs; ++i) job(i);
        return;
    }
    std::atomic<size_t> next{0};
    std::exception_ptr failure;
    std::mutex failureLock;
    auto work = [&] {
        try {
            for (size_t i; (i = next++) < jobs;) job(i);
        } catch (...) {
            next = jobs;
            std::lock_guard<std::mutex> hold(failureLock);
            if (!failure) failure = std::current_exception();
        }
    };
    std::vector<std::thread> pool;
    for (size_t i = 0; i < workers; ++i) pool.emplace_back(work);
    for (auto& thread : pool) thread.join();
    if (failure) std::rethrow_exception(failure);
}

}  // namespace somatic
