#ifndef PARMCB_APPROX_SVA_ISO_BS_HPP_
#define PARMCB_APPROX_SVA_ISO_BS_HPP_

//    Copyright (C) Dimitrios Michail 2019 - 2026.
// Distributed under the Boost Software License, Version 1.0.
//    (See accompanying file LICENSE_1_0.txt or copy at
//          https://www.boost.org/LICENSE_1_0.txt)

#include <cstddef>
#include <cstdint>
#include <random>

#include <parmcb/config.hpp>
#include <parmcb/detail/approx_spanner.hpp>
#include <parmcb/detail/directed_approx.hpp>
#include <parmcb/parmcb_approx_sva_directed.hpp>
#include <parmcb/parmcb_sva_directed_iso_bs.hpp>
#include <parmcb/parmcb_sva_iso_bs.hpp>

/**
 * @file
 * Approximate minimum cycle bases with the binary search over the isometric cycles as the exact algorithm of the
 * spanner. The binary search algorithms are randomized: the weight guarantee holds with probability at least
 * 1 - error, and the result is always a cycle basis.
 */

namespace parmcb {

/**
 * Compute a (2k-1)-approximate minimum cycle basis of an undirected graph with a spanner, and the algorithm of
 * mcb_sva_iso_binary_search() for the spanner. The graph may have loops and multiple edges, but the spanner does not.
 *
 * @param g an undirected graph with non-negative edge weights
 * @param weight the edge weights
 * @param k the approximation parameter, a positive integer
 * @param out output iterator for the cycles, a back insert iterator of a container of std::list<Edge>
 * @return the weight of the cycle basis
 */
template<class Graph, class WeightMap, class CycleOutputIterator>
typename boost::property_traits<WeightMap>::value_type approx_mcb_sva_iso_binary_search(const Graph &g,
        const WeightMap &weight, std::size_t k, CycleOutputIterator out, double error = 1e-6,
        std::uint64_t seed = std::random_device { }(), std::size_t block_size = 16, std::size_t combinations = 0) {
    detail::check_approx_error(error);
    auto exact_algo = [=](const Graph &spanner, const WeightMap &spanner_weight, CycleOutputIterator spanner_out) {
        return mcb_sva_iso_binary_search(spanner, spanner_weight, spanner_out, error, seed, block_size, combinations);
    };
    parmcb::detail::BaseApproxSpannerAlgorithm<Graph, WeightMap, CycleOutputIterator, false> algo(g, weight,
            boost::get(boost::vertex_index, g), k, exact_algo);
    return algo.run(out);
}

#ifdef PARMCB_HAVE_TBB

/**
 * Parallel version of approx_mcb_sva_iso_binary_search(), using TBB.
 */
template<class Graph, class WeightMap, class CycleOutputIterator>
typename boost::property_traits<WeightMap>::value_type approx_mcb_sva_iso_binary_search_tbb(const Graph &g,
        const WeightMap &weight, std::size_t k, CycleOutputIterator out, double error = 1e-6,
        std::uint64_t seed = std::random_device { }(), std::size_t block_size = 16, std::size_t combinations = 0) {
    detail::check_approx_error(error);
    auto exact_algo = [=](const Graph &spanner, const WeightMap &spanner_weight, CycleOutputIterator spanner_out) {
        return mcb_sva_iso_binary_search_tbb(spanner, spanner_weight, spanner_out, error, seed, block_size,
                combinations);
    };
    parmcb::detail::BaseApproxSpannerAlgorithm<Graph, WeightMap, CycleOutputIterator, true> algo(g, weight,
            boost::get(boost::vertex_index, g), k, exact_algo);
    return algo.run(out);
}

#endif

/**
 * Compute a (2k-1)-approximate minimum directed cycle basis with a spanner of the underlying undirected graph, and
 * the algorithm of mcb_sva_directed_iso_binary_search() for the spanner.
 *
 * @param g a directed graph, which may have loops and multiple edges, with positive edge weights
 * @param weight_map the edge weights
 * @param k the approximation parameter, a positive integer
 * @param out output iterator for the cycles, each a std::list<std::pair<Edge, int>>
 * @return the weight of the cycle basis
 */
template<class Graph, class WeightMap, class CycleOutputIterator>
typename boost::property_traits<WeightMap>::value_type approx_mcb_sva_directed_iso_binary_search(const Graph &g,
        const WeightMap &weight_map, std::size_t k, CycleOutputIterator out, double error = 1e-6,
        std::uint64_t seed = std::random_device { }(), std::size_t block_size = 16, std::size_t combinations = 0) {
    detail::check_approx_error(error);
    detail::DirectedApproxSpannerAlgorithm<Graph, WeightMap, false> algo(g, weight_map, k);
    return algo.run([&](const typename decltype(algo)::SpannerGraph &spanner, const auto &spanner_weights,
            auto spanner_out) {
        return mcb_sva_directed_iso_binary_search(spanner, spanner_weights, spanner_out, error, seed, block_size,
                combinations);
    }, out);
}

#ifdef PARMCB_HAVE_TBB

/**
 * Parallel version of approx_mcb_sva_directed_iso_binary_search(), using TBB.
 */
template<class Graph, class WeightMap, class CycleOutputIterator>
typename boost::property_traits<WeightMap>::value_type approx_mcb_sva_directed_iso_binary_search_tbb(const Graph &g,
        const WeightMap &weight_map, std::size_t k, CycleOutputIterator out, double error = 1e-6,
        std::uint64_t seed = std::random_device { }(), std::size_t block_size = 16, std::size_t combinations = 0) {
    detail::check_approx_error(error);
    detail::DirectedApproxSpannerAlgorithm<Graph, WeightMap, true> algo(g, weight_map, k);
    return algo.run([&](const typename decltype(algo)::SpannerGraph &spanner, const auto &spanner_weights,
            auto spanner_out) {
        return mcb_sva_directed_iso_binary_search_tbb(spanner, spanner_weights, spanner_out, error, seed, block_size,
                combinations);
    }, out);
}

#endif

} // parmcb

#endif
