#ifndef PARMCB_APPROX_SVA_DIRECTED_HPP_
#define PARMCB_APPROX_SVA_DIRECTED_HPP_

//    Copyright (C) Dimitrios Michail 2019 - 2026.
// Distributed under the Boost Software License, Version 1.0.
//    (See accompanying file LICENSE_1_0.txt or copy at
//          https://www.boost.org/LICENSE_1_0.txt)

#include <cstdint>
#include <random>
#include <stdexcept>

#include <parmcb/detail/directed_approx.hpp>
#include <parmcb/parmcb_dir_sva_signed.hpp>
#include <parmcb/parmcb_sva_directed.hpp>

/**
 * @file
 * Approximate minimum cycle basis of directed graphs.
 *
 * Computes a cycle basis of weight at most 2k-1 times the weight of a minimum cycle basis, for any integer k >= 1,
 * by computing an exact minimum cycle basis on a (2k-1)-spanner of the underlying undirected graph. See
 * Kavitha, Mehlhorn, Michail: New approximation algorithms for minimum cycle bases of graphs, Algorithmica 59(4),
 * 2011. The spanner has O(n^(1+1/k)) edges, hence the exact algorithm runs on a much smaller graph. For k = 1 the
 * result is an exact minimum cycle basis.
 *
 * The output cycles and the conditions on the graph and the weights are as in mcb_sva_directed(). The edge weights
 * must be positive. The algorithm of the exact computation on the spanner is randomized (Monte Carlo): the weight
 * guarantee holds with probability at least 1 - error. The basis is always a cycle basis.
 */

namespace parmcb {

namespace detail {

/*
 * The exact algorithm is run on the spanner, which may have no cycles at all, and in that case it does not look at
 * its parameters. They are checked here, so that invalid parameters are always rejected.
 */
inline void check_approx_error(double error) {
    if (!(error > 0.0 && error < 1.0)) {
        throw std::invalid_argument("error probability must be in (0,1)");
    }
}

} // detail

/**
 * Compute a directed approximate minimum cycle basis with the level graph algorithm for the spanner, using
 * random primes. The result has weight at most 2k-1 times the minimum with probability at least 1-error.
 *
 * @param g a directed graph (multiple edges and loops are allowed)
 * @param weight_map the positive edge weights
 * @param k the approximation parameter, a positive integer, the approximation factor is 2k-1
 * @param out output iterator for the cycles, each a std::list<std::pair<Edge, int>> with coefficients +1 and -1
 * @param error upper bound on the error probability of the randomized algorithm
 * @param seed seed of the random number generator
 * @return the weight of the cycle basis
 */
template<class Graph, class WeightMap, class CycleOutputIterator, class P = std::int64_t>
typename boost::property_traits<WeightMap>::value_type approx_mcb_sva_directed(const Graph &g,
        const WeightMap &weight_map, std::size_t k, CycleOutputIterator out, double error = 0.375,
        std::uint64_t seed = std::random_device { }()) {
    detail::check_approx_error(error);
    detail::DirectedApproxSpannerAlgorithm<Graph, WeightMap, false> algo(g, weight_map, k);
    return algo.run([&](const typename decltype(algo)::SpannerGraph &spanner, const auto &spanner_weights, auto spanner_out) {
        return mcb_sva_directed<typename decltype(algo)::SpannerGraph, typename std::decay<decltype(spanner_weights)>::type,
                decltype(spanner_out), P>(spanner, spanner_weights, spanner_out, error, seed);
    }, out);
}

/**
 * Like approx_mcb_sva_directed, but with the arithmetic modulo a prime provided by the caller. See
 * mcb_sva_directed_fixed_prime() for the conditions on the prime, which is used for the spanner.
 */
template<class Graph, class WeightMap, class CycleOutputIterator, class P = std::int64_t>
typename boost::property_traits<WeightMap>::value_type approx_mcb_sva_directed_fixed_prime(const Graph &g,
        const WeightMap &weight_map, std::size_t k, CycleOutputIterator out, const P &p) {
    // an unsigned prime is checked as the signed type of the same size, which is the one used for the arithmetic
    detail::validate_prime(detail::ArithmeticPrime<P>::convert(p));
    detail::DirectedApproxSpannerAlgorithm<Graph, WeightMap, false> algo(g, weight_map, k);
    return algo.run([&](const typename decltype(algo)::SpannerGraph &spanner, const auto &spanner_weights, auto spanner_out) {
        return mcb_sva_directed_fixed_prime<typename decltype(algo)::SpannerGraph,
                typename std::decay<decltype(spanner_weights)>::type, decltype(spanner_out), P>(spanner, spanner_weights,
                spanner_out, p);
    }, out);
}

/**
 * Like approx_mcb_sva_directed, with the first and second shortest paths algorithm for the spanner.
 */
template<class Graph, class WeightMap, class CycleOutputIterator, class P = std::int64_t>
typename boost::property_traits<WeightMap>::value_type approx_mcb_dir_sva_signed_monte_carlo(const Graph &g,
        const WeightMap &weight_map, std::size_t k, CycleOutputIterator out, double error = 0.375,
        std::uint64_t seed = std::random_device { }()) {
    detail::check_approx_error(error);
    detail::DirectedApproxSpannerAlgorithm<Graph, WeightMap, false> algo(g, weight_map, k);
    return algo.run([&](const typename decltype(algo)::SpannerGraph &spanner, const auto &spanner_weights, auto spanner_out) {
        return mcb_dir_sva_signed_monte_carlo<typename decltype(algo)::SpannerGraph,
                typename std::decay<decltype(spanner_weights)>::type, decltype(spanner_out), P>(spanner, spanner_weights,
                spanner_out, error, seed);
    }, out);
}

/**
 * Like approx_mcb_sva_directed_fixed_prime, with the first and second shortest paths algorithm for the spanner.
 */
template<class Graph, class WeightMap, class CycleOutputIterator, class P = parmcb::ptype>
typename boost::property_traits<WeightMap>::value_type approx_mcb_dir_sva_signed(const Graph &g,
        const WeightMap &weight_map, std::size_t k, const P &p, CycleOutputIterator out) {
    // an unsigned prime is checked as the signed type of the same size, which is the one used for the arithmetic
    detail::validate_prime(detail::ArithmeticPrime<P>::convert(p));
    detail::DirectedApproxSpannerAlgorithm<Graph, WeightMap, false> algo(g, weight_map, k);
    return algo.run([&](const typename decltype(algo)::SpannerGraph &spanner, const auto &spanner_weights, auto spanner_out) {
        return mcb_dir_sva_signed<typename decltype(algo)::SpannerGraph,
                typename std::decay<decltype(spanner_weights)>::type, decltype(spanner_out), P>(spanner, spanner_weights, p,
                spanner_out);
    }, out);
}

#ifdef PARMCB_HAVE_TBB

/**
 * Parallel version of approx_mcb_sva_directed, using TBB. Gives exactly the same result for the same seed.
 */
template<class Graph, class WeightMap, class CycleOutputIterator, class P = std::int64_t>
typename boost::property_traits<WeightMap>::value_type approx_mcb_sva_directed_tbb(const Graph &g,
        const WeightMap &weight_map, std::size_t k, CycleOutputIterator out, double error = 0.375,
        std::uint64_t seed = std::random_device { }()) {
    detail::check_approx_error(error);
    detail::DirectedApproxSpannerAlgorithm<Graph, WeightMap, true> algo(g, weight_map, k);
    return algo.run([&](const typename decltype(algo)::SpannerGraph &spanner, const auto &spanner_weights, auto spanner_out) {
        return mcb_sva_directed_tbb<typename decltype(algo)::SpannerGraph, typename std::decay<decltype(spanner_weights)>::type,
                decltype(spanner_out), P>(spanner, spanner_weights, spanner_out, error, seed);
    }, out);
}

/**
 * Parallel version of approx_mcb_sva_directed_fixed_prime, using TBB.
 */
template<class Graph, class WeightMap, class CycleOutputIterator, class P = std::int64_t>
typename boost::property_traits<WeightMap>::value_type approx_mcb_sva_directed_fixed_prime_tbb(const Graph &g,
        const WeightMap &weight_map, std::size_t k, CycleOutputIterator out, const P &p) {
    // an unsigned prime is checked as the signed type of the same size, which is the one used for the arithmetic
    detail::validate_prime(detail::ArithmeticPrime<P>::convert(p));
    detail::DirectedApproxSpannerAlgorithm<Graph, WeightMap, true> algo(g, weight_map, k);
    return algo.run([&](const typename decltype(algo)::SpannerGraph &spanner, const auto &spanner_weights, auto spanner_out) {
        return mcb_sva_directed_fixed_prime_tbb<typename decltype(algo)::SpannerGraph,
                typename std::decay<decltype(spanner_weights)>::type, decltype(spanner_out), P>(spanner, spanner_weights,
                spanner_out, p);
    }, out);
}

/**
 * Parallel version of approx_mcb_dir_sva_signed_monte_carlo, using TBB.
 */
template<class Graph, class WeightMap, class CycleOutputIterator, class P = std::int64_t>
typename boost::property_traits<WeightMap>::value_type approx_mcb_dir_sva_signed_monte_carlo_tbb(const Graph &g,
        const WeightMap &weight_map, std::size_t k, CycleOutputIterator out, double error = 0.375,
        std::uint64_t seed = std::random_device { }()) {
    detail::check_approx_error(error);
    detail::DirectedApproxSpannerAlgorithm<Graph, WeightMap, true> algo(g, weight_map, k);
    return algo.run([&](const typename decltype(algo)::SpannerGraph &spanner, const auto &spanner_weights, auto spanner_out) {
        return mcb_dir_sva_signed_monte_carlo_tbb<typename decltype(algo)::SpannerGraph,
                typename std::decay<decltype(spanner_weights)>::type, decltype(spanner_out), P>(spanner, spanner_weights,
                spanner_out, error, seed);
    }, out);
}

/**
 * Parallel version of approx_mcb_dir_sva_signed, using TBB.
 */
template<class Graph, class WeightMap, class CycleOutputIterator, class P = parmcb::ptype>
typename boost::property_traits<WeightMap>::value_type approx_mcb_dir_sva_signed_tbb(const Graph &g,
        const WeightMap &weight_map, std::size_t k, const P &p, CycleOutputIterator out) {
    // an unsigned prime is checked as the signed type of the same size, which is the one used for the arithmetic
    detail::validate_prime(detail::ArithmeticPrime<P>::convert(p));
    detail::DirectedApproxSpannerAlgorithm<Graph, WeightMap, true> algo(g, weight_map, k);
    return algo.run([&](const typename decltype(algo)::SpannerGraph &spanner, const auto &spanner_weights, auto spanner_out) {
        return mcb_dir_sva_signed_tbb<typename decltype(algo)::SpannerGraph,
                typename std::decay<decltype(spanner_weights)>::type, decltype(spanner_out), P>(spanner, spanner_weights, p,
                spanner_out);
    }, out);
}

#endif

} // parmcb

#endif
