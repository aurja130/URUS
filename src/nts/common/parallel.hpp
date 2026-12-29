// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Aurora Jahan
// Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.

#pragma once

// The execution layer: parallel loops over work blocks and deterministic reductions, with
// results bit-for-bit identical for every thread count (milestone 1 plan §3 PostM1.6-x1).
//
// A loop over `item_count` items (nodes, matrix rows, vector entries, planes) is cut into work
// blocks of a fixed `block_size`, a constant of the item kind and never derived from the thread
// count. The blocks run concurrently on up to Parallelism::thread_count() threads; the blocks of
// one loop must write disjoint memory. A reduction computes one partial per block, each in item
// order, and folds the partials in block order, so its value does not depend on the thread count
// or on which thread ran which block. OpenMP is used only in parallel.cpp.
//
// Loop bodies must not throw. Every block runs through a noexcept trampoline that calls
// std::terminate on an exception leaving the body, at every thread count, serial included, never
// only on the parallel path. Bodies must not start another parallel loop. They are called through a
// const reference, so a body that changes its own captured state does not compile; shared output
// goes through captured pointers or references to disjoint elements.

#include <cstddef>
#include <exception>
#include <type_traits>
#include <utility>
#include <vector>

namespace nts {

// The number of threads a run computes with, chosen once by the program (urus --threads) and
// passed down to every parallel loop. Never a global.
class Parallelism {
public:
    // Precondition (asserted): thread_count >= 1.
    explicit Parallelism(std::size_t thread_count);

    [[nodiscard]] std::size_t thread_count() const noexcept { return thread_count_; }

    // One thread: every loop runs its blocks in order on the calling thread.
    [[nodiscard]] static Parallelism serial() { return Parallelism(1); }

private:
    std::size_t thread_count_;
};

// std::thread::hardware_concurrency(), or 1 when it reports 0.
[[nodiscard]] std::size_t hardware_thread_count() noexcept;

// Block sizes, in items per work block. Fixed by the item kind; never derived from the thread
// count, so the cut of a loop, and with it every reduction, depends only on the problem.
inline constexpr std::size_t node_block_size = 64;     // nodes (nodal update, CMFD assembly)
inline constexpr std::size_t vector_block_size = 1024; // vector entries or matrix rows
inline constexpr std::size_t channel_block_size = 1;   // coolant channels, each a long solve

// The items [begin, end) of one work block.
struct BlockRange {
    std::size_t begin = 0;
    std::size_t end = 0;
};

// The number of blocks of `block_size` items covering [0, item_count): ⌈item_count/block_size⌉,
// 0 for no items. Precondition: block_size >= 1.
[[nodiscard]] constexpr std::size_t block_count(std::size_t item_count,
                                                std::size_t block_size) noexcept {
    return (item_count + block_size - 1) / block_size;
}

// Block `block` of that cut: [block·block_size, min(item_count, (block + 1)·block_size)).
// Precondition: block < block_count(item_count, block_size).
[[nodiscard]] constexpr BlockRange block_range(std::size_t block, std::size_t item_count,
                                               std::size_t block_size) noexcept {
    const std::size_t begin = block * block_size;
    const std::size_t end = begin + block_size < item_count ? begin + block_size : item_count;
    return {.begin = begin, .end = end};
}

namespace detail {

// Calls call(context, block) exactly once for every block in [0, block_count), on up to
// thread_count threads, and returns when all have finished. Serial, in block order, on the
// calling thread when thread_count == 1 or block_count <= 1. Precondition: thread_count >= 1.
void run_blocks(std::size_t thread_count, std::size_t block_count,
                void (*call)(void* context, std::size_t block) noexcept, void* context);

} // namespace detail

// Calls body(block) once for each block in [0, block_count), concurrently on up to
// parallelism.thread_count() threads. `body` is copied once and called through a const
// reference from every thread. The body must not throw: an exception terminates the program at
// every thread count.
template <class Body>
void for_each_block(const Parallelism& parallelism, std::size_t block_count, Body&& body) {
    using Callable = std::decay_t<Body>;
    Callable callable(std::forward<Body>(body));
    detail::run_blocks(
        parallelism.thread_count(), block_count,
        [](void* context, std::size_t block) noexcept {
            try {
                std::as_const (*static_cast<Callable*>(context))(block);
            } catch (...) {
                std::terminate();
            }
        },
        &callable);
}

// Calls body(range) for each work block of `block_size` items covering [0, item_count). The body
// must not throw (see for_each_block).
template <class Body>
void for_each_range(const Parallelism& parallelism, std::size_t item_count, std::size_t block_size,
                    Body&& body) {
    using Callable = std::decay_t<Body>;
    const Callable callable(std::forward<Body>(body));
    for_each_block(parallelism, block_count(item_count, block_size),
                   [&callable, item_count, block_size](std::size_t block) {
                       callable(block_range(block, item_count, block_size));
                   });
}

// The deterministic reduction. partial[b] = block_value(range of block b) for every work block
// of `block_size` items covering [0, item_count), computed concurrently; then, in block order,
// result = combine(…combine(combine(identity, partial[0]), partial[1])…, partial[n−1]).
// block_value must compute its partial in item order and must not throw (see for_each_block).
// With no items the result is `identity`. T must not be bool: a packed std::vector<bool> would
// share words between neighbouring blocks.
template <class T, class BlockValue, class Combine>
[[nodiscard]] T reduce_blocks(const Parallelism& parallelism, std::size_t item_count,
                              std::size_t block_size, T identity, BlockValue&& block_value,
                              Combine&& combine) {
    static_assert(!std::is_same_v<T, bool>,
                  "reduce_blocks partials must not be bool: std::vector<bool> packs neighbouring "
                  "blocks into shared words");
    const std::size_t blocks = block_count(item_count, block_size);
    std::vector<T> partials(blocks, identity);
    T* const partial_data = partials.data();
    const std::decay_t<BlockValue> value(std::forward<BlockValue>(block_value));
    for_each_block(parallelism, blocks,
                   [partial_data, &value, item_count, block_size](std::size_t block) {
                       partial_data[block] = value(block_range(block, item_count, block_size));
                   });
    T result = std::move(identity);
    for (const T& partial : partials) {
        result = combine(std::move(result), partial);
    }
    return result;
}

// Σ term(i) over [0, item_count): each work block adds its terms in item order starting from
// 0.0, and the block sums are added in block order starting from 0.0 (reduce_blocks).
template <class Term>
[[nodiscard]] double deterministic_sum(const Parallelism& parallelism, std::size_t item_count,
                                       std::size_t block_size, Term&& term) {
    const std::decay_t<Term> term_of(std::forward<Term>(term));
    return reduce_blocks(
        parallelism, item_count, block_size, 0.0,
        [&term_of](BlockRange range) {
            double sum = 0.0;
            for (std::size_t i = range.begin; i < range.end; ++i) {
                sum += term_of(i);
            }
            return sum;
        },
        [](double sum, double partial) { return sum + partial; });
}

} // namespace nts
