// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Aurora Jahan
// Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.

#include "nts/common/parallel.hpp"

#include "nts/common/invariant.hpp"

#include <omp.h>

#ifndef _OPENMP
#error "the execution layer must be compiled with OpenMP"
#endif

#include <cstddef>
#include <limits>
#include <thread>

namespace nts {

Parallelism::Parallelism(std::size_t thread_count) : thread_count_(thread_count) {
    NTS_ASSERT(thread_count >= 1, "a parallel run needs at least one thread");
}

std::size_t hardware_thread_count() noexcept {
    const unsigned int reported = std::thread::hardware_concurrency();
    return reported == 0 ? 1 : reported;
}

namespace detail {

// Dynamic scheduling hands the next block to whichever thread is idle, so the thread that runs a
// block depends on timing. That does not affect results: each block writes only its own disjoint
// memory, and every reduction folds the per-block partials in block order after the loop
// (reduce_blocks), never in the order the blocks finished.
void run_blocks(std::size_t thread_count, std::size_t block_count,
                void (*call)(void* context, std::size_t block) noexcept, void* context) {
    NTS_ASSERT(thread_count >= 1, "a parallel loop needs at least one thread");
    if (thread_count == 1 || block_count <= 1) {
        for (std::size_t block = 0; block < block_count; ++block) {
            call(context, block);
        }
        return;
    }
    NTS_ASSERT(!omp_in_parallel(), "parallel loops must not be nested");
    const std::size_t team = thread_count < block_count ? thread_count : block_count;
    NTS_ASSERT(team <= static_cast<std::size_t>(std::numeric_limits<int>::max()),
               "thread count exceeds the range of the OpenMP team size");
#pragma omp parallel for num_threads(static_cast<int>(team)) schedule(dynamic, 1)
    for (std::size_t block = 0; block < block_count; ++block) {
        call(context, block);
    }
}

} // namespace detail

} // namespace nts
