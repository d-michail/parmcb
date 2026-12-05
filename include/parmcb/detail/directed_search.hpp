#ifndef PARMCB_DETAIL_DIRECTED_SEARCH_HPP_
#define PARMCB_DETAIL_DIRECTED_SEARCH_HPP_

//    Copyright (C) Dimitrios Michail 2019 - 2026.
// Distributed under the Boost Software License, Version 1.0.
//    (See accompanying file LICENSE_1_0.txt or copy at
//          https://www.boost.org/LICENSE_1_0.txt)

#include <atomic>
#include <cstddef>
#include <limits>
#include <utility>
#include <vector>

#include <parmcb/config.hpp>

#ifdef PARMCB_HAVE_TBB
#include <tbb/blocked_range.h>
#include <tbb/parallel_for.h>
#include <tbb/parallel_reduce.h>
#endif

namespace parmcb {

namespace detail {

/**
 * The best cycle found by the searches from a set of source vertices.
 */
template<class W>
struct DirectedCandidate {
    bool found = false;
    W weight = W();
    std::size_t num_edges = 0;
    std::size_t source = 0;
    std::vector<std::pair<std::size_t, int>> walk;
};

/**
 * Total order on candidates: by weight, then number of edges, then source vertex. As the order is total, the
 * best candidate does not depend on the order in which the searches from different sources are executed.
 */
template<class W>
bool candidate_less(const DirectedCandidate<W> &a, const DirectedCandidate<W> &b) {
    if (!b.found)
        return a.found;
    if (!a.found)
        return false;
    if (a.weight < b.weight)
        return true;
    if (b.weight < a.weight)
        return false;
    if (a.num_edges != b.num_edges)
        return a.num_edges < b.num_edges;
    return a.source < b.source;
}

template<class W>
DirectedCandidate<W> candidate_min(DirectedCandidate<W> a, DirectedCandidate<W> b) {
    return candidate_less(b, a) ? std::move(b) : std::move(a);
}

/**
 * The weight of the best cycle found so far by any of the searches, shared between concurrent searches. It is only
 * used to avoid exploring paths heavier than a cycle which is already known, hence it never changes the result.
 */
template<class W>
class SharedBound {
public:
    SharedBound() :
            bound((std::numeric_limits<W>::max)()) {
    }

    /**
     * Check whether a weight is larger than the weight of a known cycle.
     */
    bool exceeds(const W &weight) const {
        return bound.load(std::memory_order_relaxed) < weight;
    }

    /**
     * The weight of the lightest cycle known, or the largest value if no cycle is known.
     */
    W value() const {
        return bound.load(std::memory_order_relaxed);
    }

    /**
     * Record the weight of a cycle.
     */
    void improve(const W &weight) {
        W current = bound.load(std::memory_order_relaxed);
        while (weight < current && !bound.compare_exchange_weak(current, weight, std::memory_order_relaxed)) {
        }
    }

private:
    std::atomic<W> bound;
};

/**
 * Find the best candidate over all source vertices 0..n-1.
 *
 * @tparam Parallel whether to execute the searches in parallel using TBB. Only effective if the library was
 *         configured with TBB support, otherwise the searches run sequentially.
 * @param chunk a function (begin, end) -> DirectedCandidate which returns the best candidate over the sources
 *        in [begin,end). It may be called concurrently, and is the place to allocate per-thread scratch memory.
 */
template<bool Parallel, class W, class Chunk>
DirectedCandidate<W> best_over_sources(std::size_t n, const Chunk &chunk) {
#ifdef PARMCB_HAVE_TBB
    if (Parallel && n > 1) {
        return tbb::parallel_reduce(tbb::blocked_range<std::size_t>(0, n), DirectedCandidate<W>(),
                [&chunk](const tbb::blocked_range<std::size_t> &r, DirectedCandidate<W> init) {
                    return candidate_min<W>(std::move(init), chunk(r.begin(), r.end()));
                },
                [](DirectedCandidate<W> a, DirectedCandidate<W> b) {
                    return candidate_min<W>(std::move(a), std::move(b));
                });
    }
#endif
    return chunk(0, n);
}

/**
 * Execute f(i) for i in [begin,end), in parallel if requested and supported.
 */
template<bool Parallel, class F>
void for_each_index(std::size_t begin, std::size_t end, const F &f) {
#ifdef PARMCB_HAVE_TBB
    if (Parallel) {
        tbb::parallel_for(tbb::blocked_range<std::size_t>(begin, end), [&f](const tbb::blocked_range<std::size_t> &r) {
            for (std::size_t i = r.begin(); i != r.end(); ++i)
                f(i);
        });
        return;
    }
#endif
    for (std::size_t i = begin; i < end; i++)
        f(i);
}

} // detail

} // parmcb

#endif
