#ifndef PARMCB_DETAIL_DIRECTED_INDEX_HPP_
#define PARMCB_DETAIL_DIRECTED_INDEX_HPP_

//    Copyright (C) Dimitrios Michail 2019 - 2026.
// Distributed under the Boost Software License, Version 1.0.
//    (See accompanying file LICENSE_1_0.txt or copy at
//          https://www.boost.org/LICENSE_1_0.txt)

#include <algorithm>
#include <cstddef>
#include <numeric>
#include <utility>
#include <vector>

#include <boost/graph/graph_traits.hpp>
#include <boost/property_map/property_map.hpp>

namespace parmcb {

namespace detail {

/**
 * Dense index of a (directed) graph used by the directed minimum cycle basis algorithm.
 *
 * Edges are numbered 0..m-1 in the order of boost::edges(). A spanning forest of the underlying
 * undirected graph is computed and every non-forest edge receives a coordinate 0..d-1 where d is
 * the dimension of the cycle space. Cycles are treated as vectors in Q^m (an edge traversed along
 * its direction contributes +1, against its direction -1). Since every cycle is determined by
 * its non-forest coordinates, support vectors only need to live in the first d coordinates.
 */
template<class Graph>
class DirectedIndex {
public:
    typedef typename boost::graph_traits<Graph>::edge_descriptor Edge;
    enum : std::size_t { NO_COORDINATE = static_cast<std::size_t>(-1) };

    /**
     * Traversal of an edge from one vertex to another.
     */
    struct Arc {
        std::size_t edge;   // edge number
        std::size_t other;  // vertex number of the other endpoint
        int sign;           // +1 if traversed from source to target, -1 otherwise
    };

    explicit DirectedIndex(const Graph &g) :
            n(boost::num_vertices(g)), adjacency(n) {
        auto vertex_index = boost::get(boost::vertex_index, g);

        std::vector<std::size_t> parent(n);
        std::iota(parent.begin(), parent.end(), 0);
        auto find = [&parent](std::size_t x) {
            while (parent[x] != x) {
                parent[x] = parent[parent[x]];
                x = parent[x];
            }
            return x;
        };

        components = n;
        auto er = boost::edges(g);
        for (auto ei = er.first; ei != er.second; ++ei) {
            const std::size_t idx = edges.size();
            edges.push_back(*ei);
            sources.push_back(vertex_index[boost::source(*ei, g)]);
            targets.push_back(vertex_index[boost::target(*ei, g)]);
            const std::size_t s = vertex_index[boost::source(*ei, g)];
            const std::size_t t = vertex_index[boost::target(*ei, g)];
            adjacency[s].push_back(Arc { idx, t, +1 });
            adjacency[t].push_back(Arc { idx, s, -1 });

            const std::size_t rs = find(s), rt = find(t);
            if (rs != rt) {
                parent[rs] = rt;
                components--;
                coordinate.push_back(NO_COORDINATE);
            } else {
                coordinate.push_back(coordinate_edge.size());
                coordinate_edge.push_back(idx);
            }
        }
    }

    std::size_t num_vertices() const {
        return n;
    }

    std::size_t num_edges() const {
        return edges.size();
    }

    std::size_t cycle_space_dimension() const {
        return coordinate_edge.size();
    }

    std::size_t weak_connected_components() const {
        return components;
    }

    const Edge& edge(std::size_t idx) const {
        return edges[idx];
    }

    /**
     * Vertex number of the source of an edge.
     */
    std::size_t source_of(std::size_t idx) const {
        return sources[idx];
    }

    /**
     * Vertex number of the target of an edge.
     */
    std::size_t target_of(std::size_t idx) const {
        return targets[idx];
    }

    const std::vector<Arc>& arcs(std::size_t v) const {
        return adjacency[v];
    }

    /**
     * Coordinate of an edge, or NO_COORDINATE if the edge is in the spanning forest.
     */
    std::size_t coordinate_of(std::size_t edge_idx) const {
        return coordinate[edge_idx];
    }

    /**
     * Edge number of the edge having a given coordinate.
     */
    std::size_t edge_of_coordinate(std::size_t c) const {
        return coordinate_edge[c];
    }

private:
    std::size_t n;
    std::size_t components;
    std::vector<Edge> edges;
    std::vector<std::size_t> sources;
    std::vector<std::size_t> targets;
    std::vector<std::vector<Arc>> adjacency;
    std::vector<std::size_t> coordinate;
    std::vector<std::size_t> coordinate_edge;
};

/**
 * Convert a closed walk, given as a list of (edge number, +-1 direction of traversal), into a cycle
 * vector by summing the coefficients of every edge. An edge traversed in both directions cancels out.
 * The result is sorted by edge number.
 */
inline void accumulate_walk(std::vector<std::pair<std::size_t, int>> walk,
        std::vector<std::pair<std::size_t, int>> &cycle) {
    std::sort(walk.begin(), walk.end());
    cycle.clear();
    for (std::size_t i = 0; i < walk.size();) {
        std::size_t j = i;
        int coef = 0;
        while (j < walk.size() && walk[j].first == walk[i].first) {
            coef += walk[j].second;
            j++;
        }
        if (coef != 0) {
            cycle.emplace_back(walk[i].first, coef);
        }
        i = j;
    }
}

} // detail

} // parmcb

#endif
