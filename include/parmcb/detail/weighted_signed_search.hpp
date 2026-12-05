#ifndef PARMCB_DETAIL_WEIGHTED_SIGNED_SEARCH_HPP_
#define PARMCB_DETAIL_WEIGHTED_SIGNED_SEARCH_HPP_

//    Copyright (C) Dimitrios Michail 2019 - 2026.
// Distributed under the Boost Software License, Version 1.0.
//    (See accompanying file LICENSE_1_0.txt or copy at
//          https://www.boost.org/LICENSE_1_0.txt)

#include <cstddef>
#include <cstdint>
#include <limits>
#include <map>
#include <memory>
#include <set>
#include <tuple>
#include <utility>
#include <vector>

#include <functional>

#include <boost/graph/graph_traits.hpp>
#include <boost/property_map/property_map.hpp>

#include <parmcb/detail/directed_index.hpp>
#include <parmcb/profile.hpp>
#include <parmcb/detail/util.hpp>

/**
 * @file
 * Shortest odd cycles of a weighted undirected graph, with a bidirectional Dijkstra on the signed graph.
 *
 * This is the search of bidirectional_signed_dijkstra(), written for being executed very many times on the same
 * graph. It does exactly the same operations, in the same order, and finds the same cycles. The differences are only
 * in how the memory is used:
 *
 * - the graph is converted once to a compact adjacency with edge numbers and a vector of the weights,
 * - the signed edges and the hidden edges are flags in vectors instead of sets of edges,
 * - the distances, the predecessors and the heaps of the search are allocated once for every thread and reset
 *   by using a stamp, instead of being allocated and initialized, with a size of two times the number of vertices,
 *   for every single search.
 *
 * The data which is shared by all the searches is in WeightedSignedGraph, which is not changed by a search. The memory
 * of a search is in a WeightedSignedWorkspace, which one thread uses at a time.
 */

namespace parmcb {

namespace detail {

/**
 * An indexed 4-ary heap of vertices ordered by a distance, with decrease-key and with a cheap reset.
 *
 * The operations follow the d-ary heap of the Boost Graph Library, step by step, so that vertices with equal distance
 * come out in the same order. The Boost heap cannot be emptied without popping all its elements, which is the
 * reason for this class.
 */
template<class WeightType>
class SignedVertexHeap {
public:
    SignedVertexHeap(const std::vector<WeightType> &dist, std::vector<std::size_t> &index_in_heap) :
            _dist(dist), _pos(index_in_heap) {
    }

    bool empty() const {
        return _data.empty();
    }

    void clear() {
        _data.clear();
    }

    std::size_t top() const {
        return _data[0];
    }

    void push(std::size_t v) {
        const std::size_t index = _data.size();
        _data.push_back(v);
        _pos[v] = index;
        up(index);
    }

    void pop() {
        if (_data.size() != 1) {
            _data[0] = _data.back();
            _pos[_data[0]] = 0;
            _data.pop_back();
            down();
        } else {
            _data.pop_back();
        }
    }

    // the distance of v has decreased
    void update(std::size_t v) {
        up(_pos[v]);
    }

private:
    static const std::size_t ARITY = 4;

    void up(std::size_t index) {
        if (index == 0)
            return;
        const std::size_t moved = _data[index];
        const WeightType moved_dist = _dist[moved];
        while (index != 0) {
            const std::size_t parent = (index - 1) / ARITY;
            const std::size_t parent_value = _data[parent];
            if (!std::less<WeightType>()(moved_dist, _dist[parent_value]))
                break;
            _data[index] = parent_value;
            _pos[parent_value] = index;
            index = parent;
        }
        _data[index] = moved;
        _pos[moved] = index;
    }

    void down() {
        if (_data.empty())
            return;
        std::size_t index = 0;
        const std::size_t moved = _data[0];
        const WeightType moved_dist = _dist[moved];
        const std::size_t size = _data.size();
        for (;;) {
            const std::size_t first_child = index * ARITY + 1;
            if (first_child >= size)
                break;
            std::size_t smallest = 0;
            WeightType smallest_dist = _dist[_data[first_child]];
            const std::size_t count = (first_child + ARITY <= size) ? ARITY : size - first_child;
            for (std::size_t i = 1; i < count; ++i) {
                const WeightType d = _dist[_data[first_child + i]];
                if (std::less<WeightType>()(d, smallest_dist)) {
                    smallest = i;
                    smallest_dist = d;
                }
            }
            if (!std::less<WeightType>()(smallest_dist, moved_dist))
                break;
            const std::size_t child_index = first_child + smallest;
            const std::size_t child_value = _data[child_index];
            _data[index] = child_value;
            _pos[child_value] = index;
            index = child_index;
        }
        _data[index] = moved;
        _pos[moved] = index;
    }

    std::vector<std::size_t> _data;
    const std::vector<WeightType> &_dist;
    std::vector<std::size_t> &_pos;
};

template<class Graph, class WeightType>
class WeightedSignedWorkspace;

/**
 * The graph, its weights, and the numbering of its vertices and edges, which all searches use.
 */
template<class Graph, class WeightMap>
class WeightedSignedGraph {
public:
    typedef typename boost::graph_traits<Graph>::vertex_descriptor Vertex;
    typedef typename boost::graph_traits<Graph>::edge_descriptor Edge;
    typedef typename boost::property_traits<WeightMap>::value_type WeightType;
    typedef WeightedSignedWorkspace<Graph, WeightType> Workspace;
    typedef std::tuple<std::set<Edge>, WeightType, bool> Result;

    WeightedSignedGraph(const Graph &g, const WeightMap &weight_map) :
            _g(g), _vertex_index(boost::get(boost::vertex_index, g)), _index(g) {
        _weights.reserve(_index.num_edges());
        for (std::size_t i = 0; i < _index.num_edges(); i++) {
            _weights.push_back(boost::get(weight_map, _index.edge(i)));
            _edge_number.emplace(_index.edge(i), i);
        }
    }

    const DirectedIndex<Graph>& index() const {
        return _index;
    }

    const std::vector<WeightType>& weights() const {
        return _weights;
    }

    std::size_t num_vertices() const {
        return _index.num_vertices();
    }

    std::size_t num_edges() const {
        return _index.num_edges();
    }

    std::size_t number_of(const Edge &e) const {
        return _edge_number.at(e);
    }

    std::size_t number_of(const Vertex &v) const {
        return _vertex_index[v];
    }

    /**
     * Create the flags of the edges of a set. An edge number has a flag of one if the edge is in the set.
     */
    std::vector<std::uint8_t> make_flags(const std::set<Edge> &edges) const {
        std::vector<std::uint8_t> flags(num_edges(), 0);
        for (const Edge &e : edges) {
            flags[number_of(e)] = 1;
        }
        return flags;
    }

    /**
     * Find a shortest path between the signed vertices (s,s_pos) and (t,t_pos), as bidirectional_signed_dijkstra()
     * does, with the same result. The path is returned as a set of the edges of the graph.
     *
     * @param ws memory of the search, used by one thread at a time
     * @param signed_flags flags of the edges in the support vector
     * @param hidden_flags flags of the edges which are not used, or null if all the edges are used
     * @param use_limit whether only cycles which weigh less than limit are of interest
     */
    Result find(Workspace &ws, const Vertex &s, bool s_pos, const Vertex &t, bool t_pos,
            const std::vector<std::uint8_t> &signed_flags, const std::vector<std::uint8_t> *hidden_flags,
            bool use_limit, const WeightType &limit) const;

private:
    const Graph &_g;
    typename boost::property_map<Graph, boost::vertex_index_t>::const_type _vertex_index;
    DirectedIndex<Graph> _index;
    std::vector<WeightType> _weights;
    std::map<Edge, std::size_t> _edge_number;
};

/**
 * The memory of a search. It is allocated once and reset with a stamp. Not thread safe, create one for every thread.
 */
template<class Graph, class WeightType>
class WeightedSignedWorkspace {
public:
    template<class WeightMap>
    explicit WeightedSignedWorkspace(const WeightedSignedGraph<Graph, WeightMap> &graph) :
            _impl(new Impl(graph.num_vertices(), graph.num_edges())) {
    }

private:
    template<class G, class W>
    friend class WeightedSignedGraph;

    typedef SignedVertexHeap<WeightType> Heap;

    // the memory of one of the two searches, one from each end. It stays where it was created, as the heap refers to it.
    struct Side {
        Side(std::size_t n2) :
                seen(n2, 0), dist(n2), pred_node(n2), pred_edge(n2), index_in_heap(n2), heap(dist, index_in_heap), source(
                        0) {
        }

        Side(const Side&) = delete;
        Side& operator=(const Side&) = delete;

        std::vector<std::uint32_t> seen;
        std::vector<WeightType> dist;
        std::vector<std::uint32_t> pred_node;
        std::vector<std::uint32_t> pred_edge;
        std::vector<std::size_t> index_in_heap;
        Heap heap;
        std::size_t source;
    };

    struct Impl {
        Impl(std::size_t n, std::size_t m) :
                sides { std::unique_ptr<Side>(new Side(2 * n)), std::unique_ptr<Side>(new Side(2 * n)) }, edge_mark(m,
                        0), stamp(0) {
        }

        std::unique_ptr<Side> sides[2];
        std::vector<std::uint32_t> edge_mark;
        std::uint32_t stamp;
    };

    std::unique_ptr<Impl> _impl;
};

template<class Graph, class WeightMap>
typename WeightedSignedGraph<Graph, WeightMap>::Result WeightedSignedGraph<Graph, WeightMap>::find(Workspace &ws,
        const Vertex &s, bool s_pos, const Vertex &t, bool t_pos, const std::vector<std::uint8_t> &signed_flags,
        const std::vector<std::uint8_t> *hidden_flags, bool use_limit, const WeightType &limit) const {

    typedef typename Workspace::Side Side;
    typedef typename DirectedIndex<Graph>::Arc Arc;

    const std::less<WeightType> compare;
    const WeightType distance_inf = (std::numeric_limits<WeightType>::max)();
    const parmcb::detail::closed_plus<WeightType> combine;
    const Result not_found = std::make_tuple(std::set<Edge> { }, distance_inf, false);

    PARMCB_LOCAL_COUNTERS(counters);
    PARMCB_LOCAL_COUNT(counters, COUNTER_SEARCHES, 1);
    auto &impl = *ws._impl;
    if (++impl.stamp == 0) {
        // the stamp wrapped around, forget everything which is marked
        for (auto &side : impl.sides)
            std::fill(side->seen.begin(), side->seen.end(), 0);
        std::fill(impl.edge_mark.begin(), impl.edge_mark.end(), 0);
        impl.stamp = 1;
    }
    const std::uint32_t stamp = impl.stamp;

    const std::size_t n = num_vertices();
    // a signed vertex (v,+) is 2v and (v,-) is 2v+1
    const std::size_t signed_s = 2 * number_of(s) + (s_pos ? 0 : 1);
    const std::size_t signed_t = 2 * number_of(t) + (t_pos ? 0 : 1);
    (void) n;

    for (int i = 0; i < 2; i++) {
        Side &side = *impl.sides[i];
        side.heap.clear();
        side.source = (i == 0) ? signed_s : signed_t;
        side.seen[side.source] = stamp;
        side.dist[side.source] = WeightType();
        side.heap.push(side.source);
        PARMCB_LOCAL_COUNT(counters, COUNTER_QUEUE_PUSHES, 1);
    }

    // the frontier which is scanned, and the other one, which are swapped after every scan
    int f = 0, o = 1;
    WeightType best_path = distance_inf;
    bool best_path_set = false;
    std::size_t best_common = 0;

    while (true) {
        Side &frontier = *impl.sides[f];
        Side &other = *impl.sides[o];

        // stopping condition
        if (frontier.heap.empty() || other.heap.empty()
                || (best_path_set
                        && !compare(combine(frontier.dist[frontier.heap.top()], other.dist[other.heap.top()]),
                                best_path))) {
            break;
        }

        // frontier scan
        const std::size_t signed_u = frontier.heap.top();
        frontier.heap.pop();
        const WeightType d_u = frontier.dist[signed_u];
        const std::size_t u = signed_u >> 1;
        const std::size_t u_sign = signed_u & 1;
        PARMCB_LOCAL_COUNT(counters, COUNTER_FRONTIER_SCANS, 1);
        PARMCB_LOCAL_COUNT(counters, COUNTER_ARCS_SCANNED, _index.arcs(u).size());

        if (use_limit && !compare(d_u, limit)) {
            // reached limit
            return not_found;
        }

        for (const Arc &arc : _index.arcs(u)) {
            if (hidden_flags != nullptr && (*hidden_flags)[arc.edge]) {
                continue;
            }
            const std::size_t w = arc.other;
            if (w == u) {
                // self-loop
                continue;
            }

            const WeightType c = combine(d_u, _weights[arc.edge]);
            if (use_limit && !compare(c, limit)) {
                // never insert if more than current minimum
                continue;
            }

            const std::size_t signed_w = 2 * w + (signed_flags[arc.edge] ? (u_sign ^ 1) : u_sign);

            // update the frontier
            if (signed_w != frontier.source) {
                if (frontier.seen[signed_w] != stamp) {
                    // first time found
                    frontier.seen[signed_w] = stamp;
                    frontier.dist[signed_w] = c;
                    frontier.pred_node[signed_w] = static_cast<std::uint32_t>(signed_u);
                    frontier.pred_edge[signed_w] = static_cast<std::uint32_t>(arc.edge);
                    frontier.heap.push(signed_w);
                    PARMCB_LOCAL_COUNT(counters, COUNTER_QUEUE_PUSHES, 1);
                } else if (compare(c, frontier.dist[signed_w])) {
                    // already reached
                    frontier.dist[signed_w] = c;
                    frontier.pred_node[signed_w] = static_cast<std::uint32_t>(signed_u);
                    frontier.pred_edge[signed_w] = static_cast<std::uint32_t>(arc.edge);
                    frontier.heap.update(signed_w);
                    PARMCB_LOCAL_COUNT(counters, COUNTER_QUEUE_UPDATES, 1);
                }
            }

            if (other.seen[signed_w] == stamp) {
                // check path with w's distance from other frontier
                const WeightType path_distance = combine(c, other.dist[signed_w]);
                if (compare(path_distance, best_path)) {
                    best_path_set = true;
                    best_path = path_distance;
                    best_common = signed_w;
                }
            }
        }

        // swap frontiers
        std::swap(f, o);
    }

    if (!best_path_set || (use_limit && !compare(best_path, limit))) {
        return not_found;
    }

    // create path if found. The weights are added in the same order as the search of bidirectional_signed_dijkstra().
    std::set<Edge> cycle;
    WeightType cycle_weight = WeightType();
    for (int step = 0; step < 2; step++) {
        const Side &side = *impl.sides[step == 0 ? f : o];
        std::size_t cur = best_common;
        while (cur != side.source) {
            const std::size_t e = side.pred_edge[cur];
            if (impl.edge_mark[e] == stamp) {
                // duplicate edge, discard cycle
                return not_found;
            }
            impl.edge_mark[e] = stamp;
            cycle.insert(_index.edge(e));
            cycle_weight += _weights[e];
            cur = side.pred_node[cur];
        }
    }
    return std::make_tuple(cycle, cycle_weight, true);
}

} // detail

} // parmcb

#endif
