#ifndef PARMCB_DETAIL_DIRECTED_APPROX_HPP_
#define PARMCB_DETAIL_DIRECTED_APPROX_HPP_

//    Copyright (C) Dimitrios Michail 2019 - 2026.
// Distributed under the Boost Software License, Version 1.0.
//    (See accompanying file LICENSE_1_0.txt or copy at
//          https://www.boost.org/LICENSE_1_0.txt)

#include <algorithm>
#include <cstddef>
#include <functional>
#include <iterator>
#include <list>
#include <map>
#include <queue>
#include <stdexcept>
#include <utility>
#include <vector>

#include <boost/graph/adjacency_list.hpp>
#include <boost/graph/graph_traits.hpp>
#include <boost/property_map/property_map.hpp>

#include <parmcb/config.hpp>
#include <parmcb/detail/directed_index.hpp>
#include <parmcb/detail/directed_search.hpp>
#include <parmcb/profile.hpp>

/**
 * @file
 * Approximate minimum cycle basis of a directed graph.
 *
 * The algorithm is the one of Kavitha, Mehlhorn and Michail, "New approximation algorithms for minimum cycle
 * bases of graphs", Algorithmica 59(4), 2011, extended to directed graphs (Theorem 3 of the paper). A cycle of a
 * directed graph is a cycle of the underlying undirected graph, with the coefficient +1 for the edges traversed along
 * their direction and -1 for the others, and the basis is over the rationals. The weight of a cycle does not depend
 * on the direction of the edges.
 *
 * 1. Compute a (2k-1)-spanner of the underlying undirected graph.
 * 2. Compute an exact minimum cycle basis of the spanner, which has few edges.
 * 3. For every edge e = (s,t) which is not in the spanner, add the cycle made by e and a shortest path from s to t in
 *    the spanner, which ignores the direction of the edges.
 *
 * The result is a cycle basis of the graph of weight at most 2k-1 times the weight of a minimum cycle basis.
 */

namespace parmcb {

namespace detail {

template<class Graph, class WeightMap, bool Parallel>
class DirectedApproxSpannerAlgorithm {
public:
    typedef typename boost::graph_traits<Graph>::edge_descriptor Edge;
    typedef typename boost::property_traits<WeightMap>::value_type W;
    typedef std::list<std::pair<Edge, int>> Cycle;

    // graph of the spanner, with the direction of the edges as in the graph
    typedef boost::adjacency_list<boost::vecS, boost::vecS, boost::directedS, boost::no_property,
            boost::property<boost::edge_weight_t, W>> SpannerGraph;
    typedef typename boost::graph_traits<SpannerGraph>::edge_descriptor SpannerEdge;
    typedef std::list<std::pair<SpannerEdge, int>> SpannerCycle;

    DirectedApproxSpannerAlgorithm(const Graph &g, const WeightMap &weight_map, std::size_t k) :
            _index(g), _k(k), _spanner_adjacency(_index.num_vertices()), _spanner(_index.num_vertices()) {
        if (k < 1) {
            throw std::invalid_argument("Invalid value of k < 1 for the spanner construction.");
        }
        _weights.resize(_index.num_edges());
        for (std::size_t i = 0; i < _index.num_edges(); i++) {
            _weights[i] = boost::get(weight_map, _index.edge(i));
            // the exact algorithm used for the spanner needs positive weights
            if (!(_weights[i] > W())) {
                throw std::invalid_argument("edge weights must be positive");
            }
        }
        construct_spanner();
    }

    std::size_t spanner_edges() const {
        return _spanner_to_graph.size();
    }

    std::size_t non_spanner_edges() const {
        return _non_spanner.size();
    }

    /**
     * Does the spanner have cycles? It has the same connected components as the graph.
     */
    bool spanner_has_cycles() const {
        return _spanner_to_graph.size() + _index.weak_connected_components() > _index.num_vertices();
    }

    /**
     * Compute the minimum cycle basis of the spanner with the exact algorithm, and output its cycles as cycles of
     * the graph. The exact algorithm may be a collective one, which outputs its cycles at one process only.
     *
     * @return the weight of the basis, as the exact algorithm returns it
     */
    template<class ExactAlgorithm, class CycleOutputIterator>
    W run_spanner_exact(const ExactAlgorithm &exact, CycleOutputIterator out) {
        std::vector<SpannerCycle> spanner_cycles;
        auto spanner_weights = boost::get(boost::edge_weight, _spanner);
        const W weight = exact(_spanner, spanner_weights, std::back_inserter(spanner_cycles));
        for (const auto &sc : spanner_cycles) {
            Cycle c;
            for (const auto &se : sc) {
                c.emplace_back(_index.edge(_spanner_edge_to_graph.at(se.first)), se.second);
            }
            *out++ = std::move(c);
        }
        return weight;
    }

    /**
     * The cycle of the i-th edge which is not in the spanner, as the numbers of the edges of the graph with their
     * coefficients.
     *
     * @return the weight of the cycle
     */
    W non_spanner_cycle(std::size_t i, std::vector<std::pair<std::uint32_t, int>> &numbers) const {
        numbers.clear();
        return cycle_numbers_of_non_spanner_edge(_non_spanner[i], numbers);
    }

    /**
     * The edge of the graph with a number.
     */
    Edge edge(std::size_t number) const {
        return _index.edge(number);
    }

    /**
     * Compute the cycles. The exact algorithm is a function object which computes a directed minimum cycle basis of
     * the spanner: exact(spanner, weight_map, output_iterator) returns the weight of the basis.
     */
    template<class ExactAlgorithm, class CycleOutputIterator>
    W run(const ExactAlgorithm &exact, CycleOutputIterator out) {
        PARMCB_PHASE(phase_approx_total, PHASE_APPROX_TOTAL);
        W total = W();

        // exact minimum cycle basis of the spanner
        if (spanner_has_cycles()) {
            PARMCB_PHASE(phase_spanner_exact, PHASE_SPANNER_EXACT);
            total += run_spanner_exact(exact, out);
        }

        // cycles of the edges which are not in the spanner
        {
            PARMCB_PHASE(phase_spanner_extend, PHASE_SPANNER_EXTEND);
            PARMCB_COUNT(COUNTER_EXTEND_SEARCHES, _non_spanner.size());
            std::vector<Cycle> cycles(_non_spanner.size());
            std::vector<W> weights(_non_spanner.size());
            for_each_index<Parallel>(0, _non_spanner.size(), [&](std::size_t i) {
                weights[i] = cycle_of_non_spanner_edge(_non_spanner[i], cycles[i]);
            });
            for (std::size_t i = 0; i < _non_spanner.size(); i++) {
                total += weights[i];
                *out++ = std::move(cycles[i]);
            }
        }
        return total;
    }

private:
    struct SpannerArc {
        std::size_t other;
        std::size_t edge; // edge number in the graph
        int sign;         // +1 if traversed from source to target
    };

    bool _index_of_spanner_has_cycles() const {
        return spanner_has_cycles();
    }

    /*
     * Is there a path with at most max_hops edges between s and t in the spanner, ignoring the direction of the
     * edges?
     */
    bool within_hops(std::size_t s, std::size_t t, std::size_t max_hops, std::vector<std::size_t> &stamp,
            std::size_t &current) const {
        if (s == t) {
            return true;
        }
        ++current;
        std::vector<std::size_t> frontier { s }, next;
        stamp[s] = current;
        for (std::size_t hops = 1; hops <= max_hops && !frontier.empty(); hops++) {
            next.clear();
            for (std::size_t u : frontier) {
                for (const auto &a : _spanner_adjacency[u]) {
                    if (a.other == t) {
                        return true;
                    }
                    if (stamp[a.other] != current) {
                        stamp[a.other] = current;
                        next.push_back(a.other);
                    }
                }
            }
            frontier.swap(next);
        }
        return false;
    }

    void construct_spanner() {
        // greedy spanner: consider the edges by increasing weight, and add an edge if the spanner has no
        // path of at most 2k-1 edges between its endpoints. All edges of such a path have weight at most the one of
        // the edge, hence its stretch is at most 2k-1.
        PARMCB_PHASE(phase_spanner_build, PHASE_SPANNER_BUILD);
        std::vector<std::size_t> order(_index.num_edges());
        for (std::size_t i = 0; i < order.size(); i++) {
            order[i] = i;
        }
        std::stable_sort(order.begin(), order.end(), [&](std::size_t a, std::size_t b) {
            return _weights[a] < _weights[b];
        });

        std::vector<std::size_t> stamp(_index.num_vertices(), 0);
        std::size_t current = 0;
        for (std::size_t ei : order) {
            const std::size_t s = _index.source_of(ei);
            const std::size_t t = _index.target_of(ei);
            if (s != t) {
                PARMCB_COUNT(COUNTER_HOP_CHECKS, 1);
            }
            if (s != t && !within_hops(s, t, 2 * _k - 1, stamp, current)) {
                _spanner_adjacency[s].push_back(SpannerArc { t, ei, +1 });
                _spanner_adjacency[t].push_back(SpannerArc { s, ei, -1 });
                _spanner_to_graph.push_back(ei);
            } else {
                _non_spanner.push_back(ei);
            }
        }

        // the graph of the spanner, in the order the edges were added
        for (std::size_t ei : _spanner_to_graph) {
            auto added = boost::add_edge(boost::vertex(_index.source_of(ei), _spanner),
                    boost::vertex(_index.target_of(ei), _spanner), _weights[ei], _spanner);
            _spanner_edge_to_graph[added.first] = ei;
        }

        PARMCB_COUNT(COUNTER_SPANNER_EDGES, _spanner_to_graph.size());
        PARMCB_COUNT(COUNTER_NON_SPANNER_EDGES, _non_spanner.size());

#ifdef PARMCB_LOGGING
        std::cout << "Graph has " << _index.num_edges() << " edges, spanner has " << _spanner_to_graph.size()
                << " edges." << std::endl;
#endif
    }

    W cycle_of_non_spanner_edge(std::size_t ei, Cycle &cycle) const {
        std::vector<std::pair<std::uint32_t, int>> numbers;
        const W weight = cycle_numbers_of_non_spanner_edge(ei, numbers);
        for (const auto &entry : numbers) {
            cycle.emplace_back(_index.edge(entry.first), entry.second);
        }
        return weight;
    }

    // a shortest path in the spanner which ignores the direction of the edges, from s to t
    W cycle_numbers_of_non_spanner_edge(std::size_t ei, std::vector<std::pair<std::uint32_t, int>> &cycle) const {
        const std::size_t s = _index.source_of(ei);
        const std::size_t t = _index.target_of(ei);

        // the edge itself, from its source to its target
        cycle.emplace_back(static_cast<std::uint32_t>(ei), +1);
        W weight = _weights[ei];
        if (s == t) {
            return weight; // a loop
        }

        const std::size_t n = _index.num_vertices();
        std::vector<W> dist(n);
        std::vector<char> reached(n, 0), done(n, 0);
        std::vector<SpannerArc> pred(n);      // arc used to reach a vertex, 'other' is the previous vertex

        typedef std::pair<W, std::size_t> Entry;
        std::priority_queue<Entry, std::vector<Entry>, std::greater<Entry>> queue;
        dist[s] = W();
        reached[s] = 1;
        queue.push(Entry(W(), s));
        while (!queue.empty()) {
            const Entry top = queue.top();
            queue.pop();
            const std::size_t u = top.second;
            if (done[u]) {
                continue;
            }
            done[u] = 1;
            if (u == t) {
                break;
            }
            for (const auto &a : _spanner_adjacency[u]) {
                const W c = dist[u] + _weights[a.edge];
                if (!done[a.other] && (!reached[a.other] || c < dist[a.other])) {
                    reached[a.other] = 1;
                    dist[a.other] = c;
                    pred[a.other] = SpannerArc { u, a.edge, a.sign };
                    queue.push(Entry(c, a.other));
                }
            }
        }
        if (!done[t]) {
            // the spanner has the same connected components as the graph
            throw std::logic_error("no path in the spanner");
        }

        // walk from t back to s, which is the opposite direction of the search
        for (std::size_t w = t; w != s; w = pred[w].other) {
            cycle.emplace_back(static_cast<std::uint32_t>(pred[w].edge), -pred[w].sign);
            weight += _weights[pred[w].edge];
        }
        return weight;
    }

    DirectedIndex<Graph> _index;
    std::size_t _k;
    std::vector<W> _weights;
    std::vector<std::vector<SpannerArc>> _spanner_adjacency;
    std::vector<std::size_t> _spanner_to_graph; // edge numbers of the edges in the spanner
    std::vector<std::size_t> _non_spanner;      // edge numbers of the edges which are not in the spanner
    SpannerGraph _spanner;
    std::map<SpannerEdge, std::size_t> _spanner_edge_to_graph;
};

} // detail

} // parmcb

#endif
