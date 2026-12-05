#ifndef PARMCB_SVA_SIGNED_UNWEIGHTED_HPP_
#define PARMCB_SVA_SIGNED_UNWEIGHTED_HPP_

//    Copyright (C) Dimitrios Michail 2019 - 2026.
// Distributed under the Boost Software License, Version 1.0.
//    (See accompanying file LICENSE_1_0.txt or copy at
//          https://www.boost.org/LICENSE_1_0.txt)

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <iterator>
#include <limits>
#include <list>
#include <set>
#include <stdexcept>
#include <vector>

#include <boost/graph/graph_traits.hpp>

#include <parmcb/config.hpp>
#include <parmcb/profile.hpp>
#include <parmcb/detail/directed_index.hpp>
#include <parmcb/detail/directed_search.hpp>
#include <parmcb/detail/support_update.hpp>
#include <parmcb/detail/unweighted_signed_bfs.hpp>
#include <parmcb/spvecgf2.hpp>

/**
 * @file
 * Minimum cycle basis of unweighted undirected graphs.
 */

namespace parmcb {

namespace detail {

template<bool Parallel, class Graph, class CycleOutputIterator>
std::size_t mcb_sva_signed_unweighted_impl(const Graph &g, CycleOutputIterator out) {
    PARMCB_PHASE(phase_total, PHASE_TOTAL);
    PARMCB_PHASE(phase_index, PHASE_INDEX);
    DirectedIndex<Graph> index(g);
    const std::size_t n = index.num_vertices();
    const std::size_t m = index.num_edges();
    const std::size_t csd = index.cycle_space_dimension();

    std::vector<SpVecGF2<std::size_t>> support;
    support.reserve(csd);
    for (std::size_t k = 0; k < csd; k++) {
        support.emplace_back(k);
    }
    SupportVectorUpdater<std::vector<SpVecGF2<std::size_t>>, Parallel> updater(support);
    PARMCB_PHASE_END(phase_index);

    // position of every edge in the support vector, NOT_SIGNED if the edge is not in it
    std::vector<std::uint32_t> rank(m, UnweightedSignedBfs::NOT_SIGNED);

    std::size_t total = 0;
    for (std::size_t k = 0; k < csd; k++) {
        PARMCB_PHASE(phase_heuristic, PHASE_HEURISTIC);
        updater.min_support_heuristic(k);
        PARMCB_PHASE_END(phase_heuristic);

        PARMCB_PHASE(phase_search, PHASE_SEARCH);
        std::vector<std::size_t> signed_edges;
        for (auto it = support[k].begin(); it != support[k].end(); ++it) {
            signed_edges.push_back(index.edge_of_coordinate(*it));
        }
        std::sort(signed_edges.begin(), signed_edges.end());
        for (std::size_t i = 0; i < signed_edges.size(); i++) {
            rank[signed_edges[i]] = static_cast<std::uint32_t>(i);
        }

        /*
         * Shortest cycle with an odd number of edges in the support vector. The searches from the different sources
         * are independent, and the best cycle is the one with the smallest length, then smallest source.
         */
        SharedBound<std::size_t> bound;
        const bool from_all_vertices = signed_edges.size() >= n;
        const std::size_t sources = from_all_vertices ? n : signed_edges.size();
        auto chunk = [&](std::size_t begin, std::size_t end) {
            DirectedCandidate<std::size_t> best;
            UnweightedSignedBfs bfs(index);
            std::vector<std::size_t> edges;
            for (std::size_t i = begin; i < end; i++) {
                // only cycles up to the length of the shortest known cycle are of interest. Cycles of the same
                // length are still searched for, as the smallest source wins ties.
                const std::size_t max_len = bound.value();
                bool found = false;
                if (from_all_vertices) {
                    // odd closed walk through vertex i
                    found = bfs.search(index, i, 0, i, 1, rank, UnweightedSignedBfs::NOT_SIGNED, max_len, edges);
                } else if (max_len > 0) {
                    // cycle through the signed edge i, avoiding this edge and the later signed edges. The edge
                    // itself closes the path.
                    const std::size_t se = signed_edges[i];
                    const std::size_t path_len = (max_len == (std::numeric_limits<std::size_t>::max)()) ? max_len : max_len - 1;
                    found = bfs.search(index, index.source_of(se), 0, index.target_of(se), 0, rank,
                            static_cast<std::uint32_t>(i), path_len, edges);
                    if (found) {
                        edges.push_back(se);
                    }
                }
                if (found) {
                    DirectedCandidate<std::size_t> c;
                    c.found = true;
                    c.weight = edges.size();
                    c.num_edges = edges.size();
                    c.source = i;
                    for (std::size_t e : edges) {
                        c.walk.emplace_back(e, 1);
                    }
                    bound.improve(c.weight);
                    if (candidate_less(c, best)) {
                        best = std::move(c);
                    }
                }
            }
            return best;
        };
        DirectedCandidate<std::size_t> best = best_over_sources<Parallel, std::size_t>(sources, chunk);
        if (!best.found) {
            throw std::logic_error("no odd cycle found");
        }

        PARMCB_PHASE_END(phase_search);

        // update the support vectors, and output the cycle
        PARMCB_PHASE(phase_update, PHASE_SUPPORT_UPDATE);
        std::set<std::size_t> cycle_coordinates;
        std::list<typename boost::graph_traits<Graph>::edge_descriptor> cycle;
        for (const auto &we : best.walk) {
            const std::size_t c = index.coordinate_of(we.first);
            if (c != DirectedIndex<Graph>::NO_COORDINATE) {
                cycle_coordinates.insert(c);
            }
            cycle.push_back(index.edge(we.first));
        }
        updater.update(k, cycle_coordinates);
        PARMCB_PHASE_END(phase_update);
        PARMCB_PHASE(phase_output, PHASE_OUTPUT);
        total += best.walk.size();
        *out++ = std::move(cycle);

        for (std::size_t e : signed_edges) {
            rank[e] = UnweightedSignedBfs::NOT_SIGNED;
        }
        PARMCB_PHASE_END(phase_output);
        PARMCB_COUNT(COUNTER_ITERATIONS, 1);
        PARMCB_ITERATION();
    }
    return total;
}

} // detail

/**
 * Compute a minimum cycle basis of an unweighted undirected graph, where every edge has length one.
 *
 * The algorithm is the support vector algorithm with a signed graph, as in mcb_sva_signed(), where the shortest paths
 * are found with a breadth first search. It is much faster than mcb_sva_signed() with all weights equal to one.
 * Multiple edges and self-loops are supported. The graph can be of any Boost graph type with a vertex index, the
 * direction of the edges is ignored and no weight map is needed.
 *
 * @param g the graph
 * @param out output iterator for the cycles, each a std::list<Edge>
 * @return the sum of the lengths of the cycles, which is the weight of the basis
 */
template<class Graph, class CycleOutputIterator>
std::size_t mcb_sva_signed_unweighted(const Graph &g, CycleOutputIterator out) {
    return detail::mcb_sva_signed_unweighted_impl<false>(g, out);
}

#ifdef PARMCB_HAVE_TBB

/**
 * Parallel version of mcb_sva_signed_unweighted, using TBB. Gives exactly the same cycles.
 */
template<class Graph, class CycleOutputIterator>
std::size_t mcb_sva_signed_unweighted_tbb(const Graph &g, CycleOutputIterator out) {
    return detail::mcb_sva_signed_unweighted_impl<true>(g, out);
}

#endif

} // parmcb

#endif
