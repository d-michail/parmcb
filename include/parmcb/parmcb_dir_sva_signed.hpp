#ifndef PARMCB_DIR_SVA_SIGNED_HPP_
#define PARMCB_DIR_SVA_SIGNED_HPP_

//    Copyright (C) Dimitrios Michail 2019 - 2026.
// Distributed under the Boost Software License, Version 1.0.
//    (See accompanying file LICENSE_1_0.txt or copy at
//          https://www.boost.org/LICENSE_1_0.txt)

#include <cstdint>
#include <random>

#include <parmcb/arithmetic.hpp>
#include <parmcb/parmcb_sva_directed.hpp>

/**
 * @file
 * Directed minimum cycle basis using first and second shortest paths.
 *
 * This is a variation of the algorithm of parmcb_sva_directed.hpp. In every iteration the shortest cycle
 * which is not orthogonal to the support vector is computed from, for every pair of vertices, a first
 * shortest path and a second shortest path with a different residue modulo p. Both variations compute the
 * same results. See parmcb_sva_directed.hpp for details about cycles of directed graphs, the possible
 * input graphs, and the format of the output.
 */

namespace parmcb {

/**
 * Compute a directed minimum cycle basis using a given prime number.
 *
 * @param g a directed graph with positive edge weights
 * @param weight_map the edge weights
 * @param p a prime number, with p >= d^2 where d is the dimension of the cycle space. Any integer type
 *        can be used, for example parmcb::ptype which is unbounded.
 * @param out output iterator, receiving one std::list<std::pair<Edge,int>> per cycle
 * @return the weight of the cycle basis
 */
template<class Graph, class WeightMap, class CycleOutputIterator, class P = parmcb::ptype>
typename boost::property_traits<WeightMap>::value_type mcb_dir_sva_signed(const Graph &g, const WeightMap &weight_map,
        const P &p, CycleOutputIterator out) {
    return detail::mcb_directed_fixed_prime<detail::PairPathsKernel>(g, weight_map, out, p);
}

/**
 * Compute a directed minimum cycle basis with a randomized Monte-Carlo algorithm, with error probability
 * at most error. See mcb_sva_directed().
 */
template<class Graph, class WeightMap, class CycleOutputIterator, class P = std::int64_t>
typename boost::property_traits<WeightMap>::value_type mcb_dir_sva_signed_monte_carlo(const Graph &g,
        const WeightMap &weight_map, CycleOutputIterator out, double error = 0.375,
        std::uint64_t seed = std::random_device { }()) {
    return detail::mcb_directed_monte_carlo<detail::PairPathsKernel, Graph, WeightMap, CycleOutputIterator, P>(g,
            weight_map, out, error, seed);
}

#ifdef PARMCB_HAVE_TBB

/**
 * Parallel version of mcb_dir_sva_signed, using TBB. Gives exactly the same result.
 */
template<class Graph, class WeightMap, class CycleOutputIterator, class P = parmcb::ptype>
typename boost::property_traits<WeightMap>::value_type mcb_dir_sva_signed_tbb(const Graph &g, const WeightMap &weight_map,
        const P &p, CycleOutputIterator out) {
    return detail::mcb_directed_fixed_prime<detail::PairPathsKernelTbb>(g, weight_map, out, p);
}

/**
 * Parallel version of mcb_dir_sva_signed_monte_carlo, using TBB. Gives exactly the same result for the same seed.
 */
template<class Graph, class WeightMap, class CycleOutputIterator, class P = std::int64_t>
typename boost::property_traits<WeightMap>::value_type mcb_dir_sva_signed_monte_carlo_tbb(const Graph &g,
        const WeightMap &weight_map, CycleOutputIterator out, double error = 0.375,
        std::uint64_t seed = std::random_device { }()) {
    return detail::mcb_directed_monte_carlo<detail::PairPathsKernelTbb, Graph, WeightMap, CycleOutputIterator, P>(g,
            weight_map, out, error, seed);
}

#endif

} // parmcb

#endif
