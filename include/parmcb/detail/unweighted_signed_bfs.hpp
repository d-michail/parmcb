#ifndef PARMCB_DETAIL_UNWEIGHTED_SIGNED_BFS_HPP_
#define PARMCB_DETAIL_UNWEIGHTED_SIGNED_BFS_HPP_

//    Copyright (C) Dimitrios Michail 2019 - 2026.
// Distributed under the Boost Software License, Version 1.0.
//    (See accompanying file LICENSE_1_0.txt or copy at
//          https://www.boost.org/LICENSE_1_0.txt)

#include <cstddef>
#include <cstdint>
#include <limits>
#include <vector>

#include <parmcb/detail/directed_index.hpp>
#include <parmcb/profile.hpp>

/**
 * @file
 * Shortest paths in the signed graph of an unweighted undirected graph.
 *
 * The signed graph has two copies (v,+) and (v,-) of every vertex. An edge which belongs to the current support
 * vector switches the copy, any other edge keeps it. A path from (v,+) to (v,-) corresponds to a closed walk through v
 * which uses an odd number of edges of the support vector. As all edges have length one, the shortest paths are found
 * with a breadth first search, which expands the smaller of two frontiers, one from each endpoint.
 *
 * All the memory is allocated once per object and reset incrementally, as a search is executed very many times. An
 * object is used by one thread at a time.
 */

namespace parmcb {

namespace detail {

class UnweightedSignedBfs {
public:
    enum : std::uint32_t {
        NOT_SIGNED = 0xFFFFFFFFu
    };

    template<class Graph>
    explicit UnweightedSignedBfs(const DirectedIndex<Graph> &index) :
            _n(index.num_vertices()), _m(index.num_edges()), _mark(_m, 0), _stamp(0) {
        for (int side = 0; side < 2; side++) {
            _dist[side].assign(2 * _n, -1);
            _pred_node[side].assign(2 * _n, 0);
            _pred_edge[side].assign(2 * _n, 0);
        }
    }

    /**
     * Find a shortest path between the signed vertices (s,s_sign) and (t,t_sign), with a sign of 0 for + and 1 for -.
     *
     * @param index the graph
     * @param rank for every edge its position in the support vector, or NOT_SIGNED. An edge is signed if it is
     *        in the support vector
     * @param hidden_from edges with a position of at least this value in the support vector are not used
     * @param max_len only paths with at most this number of edges are of interest
     * @param edges returns the numbers of the edges of the path
     * @return whether a path was found. No path is found if the shortest one has an edge repeated, as it is
     *         then not a simple cycle, or if all the paths are longer than max_len.
     */
    template<class Graph>
    bool search(const DirectedIndex<Graph> &index, std::size_t s, int s_sign, std::size_t t, int t_sign,
            const std::vector<std::uint32_t> &rank, std::uint32_t hidden_from, std::size_t max_len,
            std::vector<std::size_t> &edges) {
        edges.clear();
        const std::uint32_t source[2] = { static_cast<std::uint32_t>(2 * s + s_sign),
                static_cast<std::uint32_t>(2 * t + t_sign) };
        if (source[0] == source[1]) {
            return true; // empty path
        }

        reset();
        PARMCB_LOCAL_COUNTERS(counters);
        PARMCB_LOCAL_COUNT(counters, COUNTER_SEARCHES, 1);
        for (int side = 0; side < 2; side++) {
            _dist[side][source[side]] = 0;
            _touched[side].push_back(source[side]);
            _level[side].assign(1, source[side]);
            _depth[side] = 0;
        }

        std::size_t best = (std::numeric_limits<std::size_t>::max)();
        std::uint32_t meet = 0;

        while (true) {
            const std::size_t depth_sum = _depth[0] + _depth[1];
            if (best <= depth_sum + 1) {
                // all vertices up to the depths are labeled, hence a path which was not found has more than
                // depth_sum edges, and best is not larger than one more than that
                break;
            }
            if (depth_sum >= max_len) {
                break; // paths found from now on are longer than max_len
            }
            if (_level[0].empty() || _level[1].empty()) {
                break; // one of the searches has seen the whole component
            }

            const int side = (_level[1].size() < _level[0].size()) ? 1 : 0;
            const int other = 1 - side;
            _next.clear();
            for (std::uint32_t u2 : _level[side]) {
                const std::int32_t d = _dist[side][u2];
                if (static_cast<std::size_t>(d) + 1 > max_len) {
                    continue;
                }
                const std::uint32_t u_sign = u2 & 1u;
                PARMCB_LOCAL_COUNT(counters, COUNTER_ARCS_SCANNED, index.arcs(u2 >> 1).size());
                for (const auto &arc : index.arcs(u2 >> 1)) {
                    const std::uint32_t r = rank[arc.edge];
                    if (r != NOT_SIGNED && r >= hidden_from) {
                        continue; // hidden edge
                    }
                    const std::uint32_t w_sign = (r != NOT_SIGNED) ? (u_sign ^ 1u) : u_sign;
                    const std::uint32_t w2 = static_cast<std::uint32_t>(2 * arc.other) + w_sign;
                    if (_dist[side][w2] != -1) {
                        continue;
                    }
                    _dist[side][w2] = d + 1;
                    _pred_node[side][w2] = u2;
                    _pred_edge[side][w2] = static_cast<std::uint32_t>(arc.edge);
                    _touched[side].push_back(w2);
                    _next.push_back(w2);

                    const std::int32_t od = _dist[other][w2];
                    if (od != -1) {
                        const std::size_t candidate = static_cast<std::size_t>(d) + 1 + static_cast<std::size_t>(od);
                        if (candidate < best) {
                            best = candidate;
                            meet = w2;
                        }
                    }
                }
            }
            _level[side].swap(_next);
            _depth[side]++;
        }

        if (best == (std::numeric_limits<std::size_t>::max)() || best > max_len) {
            return false;
        }

        // collect the edges of the two halves, a repeated edge means that the walk is not a simple cycle
        ++_stamp;
        for (int side = 0; side < 2; side++) {
            std::uint32_t cur = meet;
            while (cur != source[side]) {
                const std::uint32_t e = _pred_edge[side][cur];
                if (_mark[e] == _stamp) {
                    return false;
                }
                _mark[e] = _stamp;
                edges.push_back(e);
                cur = _pred_node[side][cur];
            }
        }
        return true;
    }

private:
    void reset() {
        for (int side = 0; side < 2; side++) {
            for (std::uint32_t v : _touched[side]) {
                _dist[side][v] = -1;
            }
            _touched[side].clear();
        }
    }

    std::size_t _n;
    std::size_t _m;
    std::vector<std::int32_t> _dist[2];
    std::vector<std::uint32_t> _pred_node[2];
    std::vector<std::uint32_t> _pred_edge[2];
    std::vector<std::uint32_t> _touched[2];
    std::vector<std::uint32_t> _level[2];
    std::size_t _depth[2] = { 0, 0 };
    std::vector<std::uint32_t> _next;
    std::vector<std::uint32_t> _mark;
    std::uint32_t _stamp;
};

} // detail

} // parmcb

#endif
