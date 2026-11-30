// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Aurora Jahan
// Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.

#include "nts/common/floating_point.hpp"
#include "nts/common/parallel.hpp"

#include <gtest/gtest.h>

#include <algorithm>
#include <array>
#include <bit>
#include <chrono>
#include <csignal>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <stdexcept>
#include <string>
#include <thread>
#include <vector>

namespace {

constexpr std::array<std::size_t, 4> thread_counts{1, 2, 3, 8};

std::uint64_t bits(double value) {
    return std::bit_cast<std::uint64_t>(value);
}

// The sum the blocked reduction must reproduce, computed here by hand: each block adds its terms
// in item order from 0.0, and the block partials are added in block order from 0.0.
double blocked_fold_of(const std::vector<double>& values, std::size_t block_size) {
    double total = 0.0;
    for (std::size_t begin = 0; begin < values.size(); begin += block_size) {
        const std::size_t end = std::min(begin + block_size, values.size());
        double partial = 0.0;
        for (std::size_t i = begin; i < end; ++i) {
            partial += values[i];
        }
        total += partial;
    }
    return total;
}

// Repeats {2^60, 1, -2^60, 1}. Left to right, each repeat leaves exactly 1 behind: the 1 added
// next to 2^60 is absorbed (the spacing there is 256), so the running total ends at 1. With blocks
// of two items, the 1 of each block is absorbed by its own 2^60 (the spacing just below 2^60 is
// 128), the block partials alternate +2^60 and -2^60, and the blocked sum is 0.
std::vector<double> absorbing_terms(std::size_t repeats) {
    const double big = 0x1p60;
    std::vector<double> values;
    for (std::size_t r = 0; r < repeats; ++r) {
        values.insert(values.end(), {big, 1.0, -big, 1.0});
    }
    return values;
}

struct MaxEntry {
    double value = 0.0;
    std::size_t index = 0;
};

// The floating-point trap must reach the worker threads. Traps are configured here, inside the
// death-test statement, before the first parallel loop of the process creates the OpenMP pool, so
// its threads (created by pthread_create, which copies the creating thread's floating-point
// environment) run with the traps on. The calling thread never divides: it only sleeps, so the
// workers take the blocks. Every other thread divides 0.0 by 0.0, so the child dies by SIGFPE only
// if a worker traps.
void divide_zero_by_zero_in_worker_blocks() {
    nts::configure_floating_point_environment();
    const nts::Parallelism parallelism(4);
    const std::thread::id calling_thread = std::this_thread::get_id();
    std::vector<double> results(64, 0.0);
    nts::for_each_block(parallelism, results.size(), [&results, calling_thread](std::size_t block) {
        if (std::this_thread::get_id() == calling_thread) {
            std::this_thread::sleep_for(std::chrono::milliseconds(2));
            return;
        }
        const volatile double zero = 0.0;
        const volatile double other_zero = 0.0;
        results[block] = zero / other_zero;
    });
}

// A body that throws in block 3 of 8. The block trampoline is noexcept, so the exception calls
// std::terminate on the serial path and on the OpenMP path alike.
void throw_in_block_three(const nts::Parallelism& parallelism) {
    nts::for_each_block(parallelism, 8, [](std::size_t block) {
        if (block == 3) {
            throw std::runtime_error("block 3 fails");
        }
    });
}

} // namespace

TEST(ParallelTest, BlockCountIsCeilingOfItemsOverBlockSize) {
    EXPECT_EQ(nts::block_count(0, 64), 0U);
    EXPECT_EQ(nts::block_count(1, 64), 1U);
    EXPECT_EQ(nts::block_count(64, 64), 1U);
    EXPECT_EQ(nts::block_count(65, 64), 2U);
    EXPECT_EQ(nts::block_count(1000, 64), 16U);
}

static_assert(nts::block_count(0, 64) == 0);
static_assert(nts::block_count(128, 64) == 2);
static_assert(nts::block_count(129, 64) == 3);
static_assert(nts::block_range(1, 100, 64).begin == 64);
static_assert(nts::block_range(1, 100, 64).end == 100);

TEST(ParallelTest, BlockRangesTileTheItemsInOrder) {
    const std::size_t item_count = 1000;
    const std::size_t block_size = 64;
    const std::size_t blocks = nts::block_count(item_count, block_size);
    ASSERT_EQ(blocks, 16U);

    std::size_t next_begin = 0;
    for (std::size_t block = 0; block < blocks; ++block) {
        const nts::BlockRange range = nts::block_range(block, item_count, block_size);
        EXPECT_EQ(range.begin, next_begin);
        EXPECT_LT(range.begin, range.end);
        EXPECT_LE(range.end - range.begin, block_size);
        next_begin = range.end;
    }
    EXPECT_EQ(next_begin, item_count);
    EXPECT_EQ(nts::block_range(blocks - 1, item_count, block_size).end, item_count);
    EXPECT_EQ(nts::block_range(blocks - 1, item_count, block_size).begin, 960U);
}

TEST(ParallelTest, SerialParallelismHasOneThread) {
    EXPECT_EQ(nts::Parallelism::serial().thread_count(), 1U);
    EXPECT_EQ(nts::Parallelism(3).thread_count(), 3U);
}

TEST(ParallelTest, HardwareThreadCountIsAtLeastOne) {
    EXPECT_GE(nts::hardware_thread_count(), 1U);
}

TEST(ParallelTest, ZeroThreadsAborts) {
    EXPECT_DEATH(static_cast<void>(nts::Parallelism(0)), "");
}

TEST(ParallelTest, ForEachBlockRunsEveryBlockExactlyOnce) {
    for (const std::size_t threads : thread_counts) {
        SCOPED_TRACE("threads=" + std::to_string(threads));
        const nts::Parallelism parallelism(threads);

        // Many blocks, more than the threads.
        std::vector<int> counts(37, 0);
        nts::for_each_block(parallelism, counts.size(),
                            [&counts](std::size_t block) { counts[block] += 1; });
        EXPECT_EQ(counts, std::vector<int>(37, 1));

        // Fewer blocks than threads.
        std::vector<int> few(2, 0);
        nts::for_each_block(parallelism, few.size(),
                            [&few](std::size_t block) { few[block] += 1; });
        EXPECT_EQ(few, std::vector<int>(2, 1));

        // No blocks: the body is never called.
        std::vector<int> none;
        nts::for_each_block(parallelism, 0, [&none](std::size_t block) {
            none.push_back(static_cast<int>(block));
        });
        EXPECT_TRUE(none.empty());
    }
}

TEST(ParallelTest, DeterministicSumMatchesBlockedFoldBitForBit) {
    const std::size_t block_size = 2;
    const std::vector<double> values = absorbing_terms(8);
    const double expected = blocked_fold_of(values, block_size);
    const double naive = [&values] {
        double total = 0.0;
        for (const double value : values) {
            total += value;
        }
        return total;
    }();

    // The data must make the order matter, or the comparison below proves nothing.
    ASSERT_NE(bits(naive), bits(expected));
    EXPECT_EQ(bits(expected), bits(0.0));
    EXPECT_EQ(bits(naive), bits(1.0));

    for (const std::size_t threads : thread_counts) {
        SCOPED_TRACE("threads=" + std::to_string(threads));
        const nts::Parallelism parallelism(threads);
        const double sum = nts::deterministic_sum(parallelism, values.size(), block_size,
                                                  [&values](std::size_t i) { return values[i]; });
        EXPECT_EQ(bits(sum), bits(expected));
    }
}

TEST(ParallelTest, ReduceBlocksMatchesBlockedFoldBitForBit) {
    const std::size_t block_size = 2;
    const std::vector<double> values = absorbing_terms(8);
    const double expected = blocked_fold_of(values, block_size);

    for (const std::size_t threads : thread_counts) {
        SCOPED_TRACE("threads=" + std::to_string(threads));
        const nts::Parallelism parallelism(threads);
        const double total = nts::reduce_blocks(
            parallelism, values.size(), block_size, 0.0,
            [&values](nts::BlockRange range) {
                double partial = 0.0;
                for (std::size_t i = range.begin; i < range.end; ++i) {
                    partial += values[i];
                }
                return partial;
            },
            [](double accumulated, double partial) { return accumulated + partial; });
        EXPECT_EQ(bits(total), bits(expected));
    }
}

TEST(ParallelTest, ReductionOfNoItemsIsTheIdentity) {
    const nts::Parallelism parallelism(4);
    EXPECT_EQ(bits(nts::deterministic_sum(parallelism, 0, 64, [](std::size_t) { return 1.0; })),
              bits(0.0));
    const double identity = nts::reduce_blocks(
        parallelism, 0, 64, 7.5, [](nts::BlockRange) { return 1.0; },
        [](double accumulated, double partial) { return accumulated + partial; });
    EXPECT_EQ(bits(identity), bits(7.5));
}

TEST(ParallelTest, ReduceBlocksSupportsCountsAndArgmax) {
    const std::size_t item_count = 1000;
    const std::size_t block_size = 64;

    // Integer counts: multiples of 3 in [0, 1000) are 0, 3, ..., 999, which is 334 of them.
    for (const std::size_t threads : thread_counts) {
        SCOPED_TRACE("threads=" + std::to_string(threads));
        const nts::Parallelism parallelism(threads);
        const std::int64_t count = nts::reduce_blocks(
            parallelism, item_count, block_size, std::int64_t{0},
            [](nts::BlockRange range) {
                std::int64_t local = 0;
                for (std::size_t i = range.begin; i < range.end; ++i) {
                    local += (i % 3 == 0) ? 1 : 0;
                }
                return local;
            },
            [](std::int64_t accumulated, std::int64_t partial) { return accumulated + partial; });
        EXPECT_EQ(count, 334);
    }

    // Argmax with a tie: the value 4 first occurs at index 2 and again at 7, 12, ...; folding in
    // block order and keeping the earlier entry on ties gives index 2 at every thread count.
    const MaxEntry identity{.value = -std::numeric_limits<double>::infinity(), .index = 0};
    for (const std::size_t threads : thread_counts) {
        SCOPED_TRACE("threads=" + std::to_string(threads));
        const nts::Parallelism parallelism(threads);
        const MaxEntry best = nts::reduce_blocks(
            parallelism, item_count, block_size, identity,
            [](nts::BlockRange range) {
                MaxEntry local{.value = -std::numeric_limits<double>::infinity(), .index = 0};
                for (std::size_t i = range.begin; i < range.end; ++i) {
                    const auto value = static_cast<double>((i * 7) % 5);
                    if (value > local.value) {
                        local = MaxEntry{.value = value, .index = i};
                    }
                }
                return local;
            },
            [](MaxEntry accumulated, const MaxEntry& partial) {
                return partial.value > accumulated.value ? partial : accumulated;
            });
        EXPECT_EQ(bits(best.value), bits(4.0));
        EXPECT_EQ(best.index, 2U);
    }
}

TEST(ParallelTest, FloatingPointTrapReachesWorkerBlocks) {
    if constexpr (!nts::floating_point_traps_enabled) {
        GTEST_SKIP() << "floating-point traps are off in NDEBUG builds";
    }
    // The OpenMP pool of the parent may already exist; the forked child would then reuse dead
    // threads. The threadsafe style re-executes the test binary, so the child starts clean.
    const std::string previous_style = testing::FLAGS_gtest_death_test_style;
    testing::FLAGS_gtest_death_test_style = "threadsafe";
    EXPECT_EXIT(divide_zero_by_zero_in_worker_blocks(), testing::KilledBySignal(SIGFPE), "");
    testing::FLAGS_gtest_death_test_style = previous_style;
}

TEST(ParallelTest, ThrowingBodyTerminatesAtEveryThreadCount) {
    const std::string previous_style = testing::FLAGS_gtest_death_test_style;
    testing::FLAGS_gtest_death_test_style = "threadsafe";
    EXPECT_EXIT(throw_in_block_three(nts::Parallelism::serial()), testing::KilledBySignal(SIGABRT),
                "");
    EXPECT_EXIT(throw_in_block_three(nts::Parallelism(4)), testing::KilledBySignal(SIGABRT), "");
    testing::FLAGS_gtest_death_test_style = previous_style;
}
