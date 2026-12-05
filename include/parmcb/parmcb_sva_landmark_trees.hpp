#ifndef PARMCB_SVA_LANDMARK_TREES_HPP_
#define PARMCB_SVA_LANDMARK_TREES_HPP_

//    Copyright (C) Dimitrios Michail 2019 - 2026.
// Distributed under the Boost Software License, Version 1.0.
//    (See accompanying file LICENSE_1_0.txt or copy at
//          https://www.boost.org/LICENSE_1_0.txt)

#include <cstdint>
#include <random>

#include <parmcb/detail/landmark_cycles.hpp>
#include <parmcb/parmcb_sva_trees.hpp>

/**
 * @file
 * The 2-approximation algorithm of Kavitha, Mehlhorn and Michail, "New approximation algorithms for minimum cycle bases
 * of graphs", Algorithmica 59(4), 2011, Section 4, for undirected graphs, with the candidate cycles of a set of landmark
 * vertices. The cycles are the ones of the edges with the landmarks, and the ones of the edges at the bunch of every
 * vertex, and the basis is computed with the support vector algorithm over that collection, as for the other trees.
 */

namespace parmcb {

/**
 * Compute a cycle basis of weight at most twice the minimum, for any weights of the edges. The weight guarantee holds
 * for any set of landmarks. The landmarks, which are chosen at random, only change the size of the collection of cycles,
 * and so the running time.
 *
 * The graph must have no loops and no multiple edges, as the other algorithms with trees.
 *
 * @param seed the seed of the choice of the landmarks
 * @param landmarks the number of landmarks, which are chosen uniformly at random, or zero to use the sample of
 *        Thorup and Zwick of the paper, which has at most sqrt(n) log n vertices in every cluster
 */
template<class Graph, class WeightMap, class CycleOutputIterator>
typename boost::property_traits<WeightMap>::value_type approx2_mcb_sva_landmark_trees(const Graph &g,
        const WeightMap &weight_map, CycleOutputIterator out, std::uint64_t seed = std::random_device { }(),
        std::size_t landmarks = 0) {
    return _mcb_sva_trees<Graph, WeightMap, CycleOutputIterator,
            parmcb::detail::LandmarkCyclesBuilder<Graph, WeightMap, false>, false>(g, weight_map, out,
            parmcb::detail::NoCertificate(),
            parmcb::detail::LandmarkCyclesBuilder<Graph, WeightMap, false>(seed, landmarks));
}

#ifdef PARMCB_HAVE_TBB

/**
 * The version which builds the shortest path trees and the candidate cycles with threads, and finds the shortest cycles
 * with threads. It gives the same cycles as approx2_mcb_sva_landmark_trees() with the same parameters.
 */
template<class Graph, class WeightMap, class CycleOutputIterator>
typename boost::property_traits<WeightMap>::value_type approx2_mcb_sva_landmark_trees_tbb(const Graph &g,
        const WeightMap &weight_map, CycleOutputIterator out, std::uint64_t seed = std::random_device { }(),
        std::size_t landmarks = 0) {
    return _mcb_sva_trees<Graph, WeightMap, CycleOutputIterator,
            parmcb::detail::LandmarkCyclesBuilder<Graph, WeightMap, true>, true>(g, weight_map, out,
            parmcb::detail::NoCertificate(),
            parmcb::detail::LandmarkCyclesBuilder<Graph, WeightMap, true>(seed, landmarks));
}

#endif

} // parmcb

#endif
