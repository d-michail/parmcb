#ifndef PARMCB_APPROX_SVA_SIGNED_UNWEIGHTED_HPP_
#define PARMCB_APPROX_SVA_SIGNED_UNWEIGHTED_HPP_

//    Copyright (C) Dimitrios Michail 2019 - 2026.
// Distributed under the Boost Software License, Version 1.0.
//    (See accompanying file LICENSE_1_0.txt or copy at
//          https://www.boost.org/LICENSE_1_0.txt)

#include <cstddef>
#include <iterator>
#include <list>
#include <utility>
#include <vector>

#include <boost/graph/graph_traits.hpp>
#include <boost/property_map/property_map.hpp>

#include <parmcb/detail/directed_approx.hpp>
#include <parmcb/parmcb_sva_signed_unweighted.hpp>

/**
 * @file
 * Approximate minimum cycle basis of unweighted undirected graphs.
 */

namespace parmcb {

namespace detail {

/*
 * Output iterator which receives the cycles of the exact algorithm, as lists of edges, and passes them to the
 * algorithm of the spanner, which expects the coefficients of the edges. The coefficients are not used in
 * undirected graphs.
 */
template<class OutputIterator>
class CycleCoefficientsIterator {
public:
    typedef std::output_iterator_tag iterator_category;
    typedef void value_type;
    typedef void difference_type;
    typedef void pointer;
    typedef void reference;

    explicit CycleCoefficientsIterator(OutputIterator out) :
            _out(out) {
    }

    template<class Cycle>
    CycleCoefficientsIterator& operator=(const Cycle &cycle) {
        std::list<std::pair<typename Cycle::value_type, int>> with_coefficients;
        for (const auto &e : cycle) {
            with_coefficients.emplace_back(e, 1);
        }
        *_out++ = std::move(with_coefficients);
        return *this;
    }

    CycleCoefficientsIterator& operator*() {
        return *this;
    }

    CycleCoefficientsIterator& operator++() {
        return *this;
    }

    CycleCoefficientsIterator& operator++(int) {
        return *this;
    }

private:
    OutputIterator _out;
};

template<bool Parallel, class Graph, class CycleOutputIterator>
std::size_t approx_mcb_sva_signed_unweighted_impl(const Graph &g, std::size_t k, CycleOutputIterator out) {
    typedef typename boost::graph_traits<Graph>::edge_descriptor Edge;
    typedef boost::constant_property_map<Edge, int> UnitWeights;

    UnitWeights unit_weights(1);
    DirectedApproxSpannerAlgorithm<Graph, UnitWeights, Parallel> algo(g, unit_weights, k);

    typedef typename DirectedApproxSpannerAlgorithm<Graph, UnitWeights, Parallel>::SpannerGraph SpannerGraph;
    std::vector<std::list<std::pair<Edge, int>>> cycles;
    const int total = algo.run([](const SpannerGraph &spanner, const auto &, auto spanner_out) {
        CycleCoefficientsIterator<decltype(spanner_out)> adapter(spanner_out);
        return static_cast<int>(mcb_sva_signed_unweighted_impl<Parallel>(spanner, adapter));
    }, std::back_inserter(cycles));

    for (const auto &c : cycles) {
        std::list<Edge> edges;
        for (const auto &e : c) {
            edges.push_back(e.first);
        }
        *out++ = std::move(edges);
    }
    return static_cast<std::size_t>(total);
}

} // detail

/**
 * Compute an approximate minimum cycle basis of an unweighted undirected graph, where every edge has length one.
 *
 * The result is a cycle basis of weight at most 2k-1 times the weight of a minimum cycle basis, for any
 * integer k >= 1, computed by finding an exact basis of a (2k-1)-spanner and adding for every edge outside
 * the spanner the cycle made by the edge and a shortest path in the spanner. For k = 1 the result is a minimum
 * cycle basis. See Kavitha, Mehlhorn, Michail: New approximation algorithms for minimum cycle bases of graphs,
 * Algorithmica 59(4), 2011. The algorithm is deterministic.
 *
 * Multiple edges and self-loops are supported. The graph can be of any Boost graph type with a vertex index,
 * the direction of the edges is ignored and no weight map is needed.
 *
 * @param g the graph
 * @param k the approximation parameter, a positive integer
 * @param out output iterator for the cycles, each a std::list<Edge>
 * @return the sum of the lengths of the cycles, which is the weight of the basis
 */
template<class Graph, class CycleOutputIterator>
std::size_t approx_mcb_sva_signed_unweighted(const Graph &g, std::size_t k, CycleOutputIterator out) {
    return detail::approx_mcb_sva_signed_unweighted_impl<false>(g, k, out);
}

#ifdef PARMCB_HAVE_TBB

/**
 * Parallel version of approx_mcb_sva_signed_unweighted, using TBB. Gives exactly the same cycles.
 */
template<class Graph, class CycleOutputIterator>
std::size_t approx_mcb_sva_signed_unweighted_tbb(const Graph &g, std::size_t k, CycleOutputIterator out) {
    return detail::approx_mcb_sva_signed_unweighted_impl<true>(g, k, out);
}

#endif

} // parmcb

#endif
