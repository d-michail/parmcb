#ifndef PARMCB_VERIFY_MINIMUM_HPP_
#define PARMCB_VERIFY_MINIMUM_HPP_

//    Copyright (C) Dimitrios Michail 2019 - 2026.
// Distributed under the Boost Software License, Version 1.0.
//    (See accompanying file LICENSE_1_0.txt or copy at
//          https://www.boost.org/LICENSE_1_0.txt)

#include <algorithm>
#include <atomic>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <functional>
#include <limits>
#include <queue>
#include <string>
#include <utility>
#include <vector>

#include <boost/graph/graph_traits.hpp>
#include <boost/property_map/property_map.hpp>

#include <parmcb/config.hpp>
#include <parmcb/verify.hpp>

#ifdef PARMCB_HAVE_TBB
#include <tbb/parallel_for.h>
#endif

/**
 * @file
 * Verification that a cycle basis of an undirected graph has minimum weight, using the certificate of the
 * algorithms with the support vector approach, see mcb_sva_signed_certified().
 *
 * The certificate is a list of sets of edges S_1, ..., S_N, one for every cycle C_1, ..., C_N of the basis, where
 * N is the dimension of the cycle space. The basis is a minimum cycle basis if
 *  - the cycles are a basis of the cycle space,
 *  - for every i, C_i has an odd number of edges in S_i, and for every j > i it has an even number of edges in S_j,
 *  - for every i, no cycle which has an odd number of edges in S_i has weight less than the weight of C_i.
 * To see this, let A be the cycles of the basis which have weight at most some number x. All the cycles with weight
 * at most x have an even intersection with the S_j of the cycles which are not in A, since otherwise C_j would not be
 * the lightest. The S_j are independent, since the matrix of the intersections is triangular with ones on its
 * diagonal. Hence, the cycles of weight at most x are in a space with dimension |A|, and A is made of independent
 * cycles. This is true for every x, which is the greedy characterization of the minimum cycle bases.
 *
 * The last condition is checked with the shortest closed walk with an odd number of edges in S_i, which has the
 * weight of a cycle since the weights are non negative. It uses a plain implementation of Dijkstra's algorithm on
 * the graph with two copies of every vertex, and nothing of the code of the algorithms. The searches are stopped
 * when the weight reaches the one of the cycle.
 */

namespace parmcb {

/** The result of a verification, which is true if the basis is a minimum cycle basis. */
struct MinimumBasisCheck {
    bool valid;                ///< true if it is a minimum cycle basis
    std::string reason;        ///< if it is not valid, why
    std::size_t cycle;         ///< if it is not valid, the number of the first cycle which fails when it is one cycle

    explicit operator bool() const {
        return valid;
    }
};

namespace detail {

template<class Function>
inline void check_for_each(std::size_t n, bool parallel, Function f) {
#ifdef PARMCB_HAVE_TBB
    if (parallel) {
        tbb::parallel_for(tbb::blocked_range<std::size_t>(0, n), [&](const tbb::blocked_range<std::size_t> &r) {
            for (std::size_t i = r.begin(); i != r.end(); ++i)
                f(i);
        });
        return;
    }
#endif
    (void) parallel;
    for (std::size_t i = 0; i < n; i++)
        f(i);
}

} // detail

/**
 * Check that a basis has minimum weight, using its certificate.
 *
 * @param g an undirected graph, which may have multiple edges and self loops
 * @param weight_map the weights of the edges, which must not be negative
 * @param cycles the cycles of the basis in the order of the output of the algorithm, each a range of edges
 * @param certificate the certificate in the same order, each a range of edges
 * @param relative_tolerance weights which differ by less than this relative amount are equal, which is needed with
 *        floating point weights
 * @param parallel use TBB, if it is available, for the independent searches
 */
template<class Graph, class WeightMap, class CycleRange, class CertificateRange>
MinimumBasisCheck check_minimum_cycle_basis(const Graph &g, const WeightMap &weight_map, const CycleRange &cycles,
        const CertificateRange &certificate, double relative_tolerance = 1e-9, bool parallel = true) {
    typedef typename boost::graph_traits<Graph>::edge_descriptor Edge;

    auto fail = [](const std::string &reason, std::size_t cycle = 0) {
        return MinimumBasisCheck { false, reason, cycle };
    };

    // the numbering of the edges, and the arcs of the graph
    auto vertex_index = boost::get(boost::vertex_index, g);
    const std::size_t n = boost::num_vertices(g);
    const auto numbering = detail::number_edges(g);
    const std::size_t m = numbering.size();
    struct Arc {
        std::size_t to;
        std::size_t edge;
        double weight;
    };
    std::vector<std::vector<Arc>> arcs(n);
    {
        auto er = boost::edges(g);
        for (auto ei = er.first; ei != er.second; ++ei) {
            const double w = static_cast<double>(boost::get(weight_map, *ei));
            if (!(w >= 0.0))
                return fail("an edge has a negative weight");
            const std::size_t number = numbering.at(*ei);
            const std::size_t s = vertex_index[boost::source(*ei, g)];
            const std::size_t t = vertex_index[boost::target(*ei, g)];
            arcs[s].push_back(Arc { t, number, w });
            if (s != t)
                arcs[t].push_back(Arc { s, number, w });
        }
    }

    // the cycles and the certificate, as numbers of edges
    std::vector<std::vector<std::size_t>> cycle_edges;
    std::vector<double> cycle_weight;
    for (const auto &cycle : cycles) {
        std::vector<std::size_t> edges;
        double w = 0.0;
        for (const Edge &e : cycle) {
            auto it = numbering.find(e);
            if (it == numbering.end())
                return fail("a cycle has an edge which is not in the graph", cycle_edges.size());
            edges.push_back(it->second);
            w += static_cast<double>(boost::get(weight_map, e));
        }
        cycle_edges.push_back(std::move(edges));
        cycle_weight.push_back(w);
    }
    const std::size_t count = cycle_edges.size();
    const std::size_t words = (m + 63) / 64;
    std::vector<std::vector<std::uint64_t>> support(count);
    {
        std::size_t j = 0;
        for (const auto &s : certificate) {
            if (j >= count)
                return fail("the certificate has more vectors than the basis has cycles");
            support[j].assign(words, 0);
            for (const Edge &e : s) {
                auto it = numbering.find(e);
                if (it == numbering.end())
                    return fail("a vector of the certificate has an edge which is not in the graph", j);
                support[j][it->second / 64] ^= std::uint64_t(1) << (it->second % 64);
            }
            j++;
        }
        if (j != count)
            return fail("the certificate has less vectors than the basis has cycles");
    }

    if (!is_undirected_cycle_basis(g, cycles))
        return fail("the cycles are not a basis of the cycle space");

    // the intersections of the cycles with the vectors of the certificate are triangular
    auto intersection = [&](std::size_t i, std::size_t j) {
        unsigned parity = 0;
        for (std::size_t e : cycle_edges[i])
            parity ^= static_cast<unsigned>((support[j][e / 64] >> (e % 64)) & 1);
        return parity;
    };
    std::atomic<std::size_t> first_wrong(count);
    detail::check_for_each(count, parallel, [&](std::size_t j) {
        for (std::size_t i = 0; i <= j; i++) {
            if (intersection(i, j) != ((i == j) ? 1u : 0u)) {
                std::size_t current = first_wrong.load();
                while (j < current && !first_wrong.compare_exchange_weak(current, j)) {
                }
                return;
            }
        }
    });
    if (first_wrong.load() < count) {
        const std::size_t j = first_wrong.load();
        return fail(intersection(j, j) != 1u ? "a cycle has an even intersection with its vector of the certificate"
                : "a cycle has an odd intersection with a vector of the certificate of a later cycle", j);
    }

    // no cycle which has an odd intersection with S_i is lighter than C_i
    std::atomic<std::size_t> lighter(count);
    detail::check_for_each(count, parallel, [&](std::size_t i) {
        if (lighter.load() < i)
            return;
        const double bound = cycle_weight[i] - relative_tolerance * std::max(1.0, cycle_weight[i]);
        if (!(bound > 0.0))
            return; // nothing is lighter
        const std::vector<std::uint64_t> &s = support[i];
        typedef std::pair<double, std::size_t> Entry; // the states are 2 * vertex + parity
        std::vector<double> dist(2 * n);
        for (std::size_t source = 0; source < n; source++) {
            std::fill(dist.begin(), dist.end(), std::numeric_limits<double>::infinity());
            std::priority_queue<Entry, std::vector<Entry>, std::greater<Entry>> queue;
            dist[2 * source] = 0.0;
            queue.push(Entry(0.0, 2 * source));
            while (!queue.empty()) {
                const Entry top = queue.top();
                queue.pop();
                if (top.first >= bound)
                    break;
                if (top.first > dist[top.second])
                    continue;
                if (top.second == 2 * source + 1) {
                    std::size_t current = lighter.load();
                    while (i < current && !lighter.compare_exchange_weak(current, i)) {
                    }
                    return;
                }
                const std::size_t u = top.second / 2;
                const std::size_t parity = top.second % 2;
                for (const Arc &a : arcs[u]) {
                    const std::size_t flip = (s[a.edge / 64] >> (a.edge % 64)) & 1;
                    const std::size_t state = 2 * a.to + (parity ^ flip);
                    const double d = top.first + a.weight;
                    if (d < dist[state]) {
                        dist[state] = d;
                        queue.push(Entry(d, state));
                    }
                }
            }
        }
    });
    if (lighter.load() < count)
        return fail("there is a cycle with an odd intersection with a vector of the certificate which is lighter than "
                "the cycle of the basis", lighter.load());

    return MinimumBasisCheck { true, std::string(), 0 };
}

/** The same as check_minimum_cycle_basis(), which returns a bool. */
template<class Graph, class WeightMap, class CycleRange, class CertificateRange>
bool is_minimum_cycle_basis(const Graph &g, const WeightMap &weight_map, const CycleRange &cycles,
        const CertificateRange &certificate, double relative_tolerance = 1e-9, bool parallel = true) {
    return check_minimum_cycle_basis(g, weight_map, cycles, certificate, relative_tolerance, parallel).valid;
}

} // parmcb

#endif
