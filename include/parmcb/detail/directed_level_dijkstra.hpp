#ifndef PARMCB_DETAIL_DIRECTED_LEVEL_DIJKSTRA_HPP_
#define PARMCB_DETAIL_DIRECTED_LEVEL_DIJKSTRA_HPP_

//    Copyright (C) Dimitrios Michail 2019 - 2026.
// Distributed under the Boost Software License, Version 1.0.
//    (See accompanying file LICENSE_1_0.txt or copy at
//          https://www.boost.org/LICENSE_1_0.txt)

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <functional>
#include <queue>
#include <unordered_map>
#include <utility>
#include <vector>

#include <parmcb/detail/directed_index.hpp>

namespace parmcb {

namespace detail {

/**
 * Find a shortest cycle (in the sense of the underlying undirected graph, where every edge may be
 * traversed in both directions) which is not orthogonal to a vector x in Z_p^m.
 *
 * Let the edge e have value x_e. A closed walk has inner product sum_e (+-x_e) with x, where the
 * sign depends on the direction of traversal. We search in the "level graph" which has p copies
 * (levels) of every vertex. Traversing an edge from u to v moves from level l to l + x_e (mod p),
 * and traversing it backwards from l to l - x_e. A closed walk from (s,0) to (s,l) with l != 0
 * is a cycle with a non-zero inner product. As in the signed graph technique for the undirected
 * case, it is enough to settle every vertex at most twice during a single-source search.
 *
 * Ties in the weight are broken in favor of the cycle with the fewest edges.
 *
 * @param index the graph index
 * @param weights positive edge weights, indexed by edge number
 * @param x the vector, indexed by edge number, with values in [0,p)
 * @param p a prime number, with p * n small enough to fit in 64 bits
 * @param cycle output, the coefficient (edge number, +-1) of every edge of the cycle
 * @param cycle_weight output, the weight of the cycle
 * @return true if a cycle was found, false otherwise
 */
template<class Graph, class W, class P>
bool shortest_nonorthogonal_cycle(const DirectedIndex<Graph> &index, const std::vector<W> &weights,
        const std::vector<P> &x, const P &p, std::vector<std::pair<std::size_t, int>> &cycle, W &cycle_weight) {

    struct Label {
        W dist;
        std::size_t num_edges;
        std::uint64_t pred;
        std::size_t pred_edge;
        int pred_sign;
    };

    struct QueueEntry {
        W dist;
        std::size_t num_edges;
        std::uint64_t key;
        bool operator>(const QueueEntry &o) const {
            if (dist < o.dist)
                return false;
            if (o.dist < dist)
                return true;
            return num_edges > o.num_edges;
        }
    };

    const std::uint64_t n = index.num_vertices();
    const std::uint64_t level_stride = n;
    const std::uint64_t modulus = static_cast<std::uint64_t>(p);

    bool best_found = false;
    W best_weight = W();
    std::size_t best_num_edges = 0;
    std::vector<std::pair<std::size_t, int>> best_walk;

    std::vector<unsigned char> settled(n, 0);
    std::vector<std::size_t> touched;
    std::unordered_map<std::uint64_t, Label> labels;
    std::priority_queue<QueueEntry, std::vector<QueueEntry>, std::greater<QueueEntry>> queue;

    for (std::uint64_t s = 0; s < n; s++) {
        labels.clear();
        queue = decltype(queue)();
        for (auto v : touched) {
            settled[v] = 0;
        }
        touched.clear();

        labels[s] = Label { W(), 0, s, 0, 0 };
        queue.push(QueueEntry { W(), 0, s });

        while (!queue.empty()) {
            const QueueEntry top = queue.top();
            queue.pop();

            const Label cur = labels.at(top.key);
            if (top.dist != cur.dist || top.num_edges != cur.num_edges) {
                continue; // stale entry
            }

            const std::uint64_t u = top.key % level_stride;
            const std::uint64_t ul = top.key / level_stride;

            if (u == s && ul != 0) {
                // found shortest closed walk from (s,0) to (s,l), l != 0
                if (!best_found || cur.dist < best_weight
                        || (!(best_weight < cur.dist) && cur.num_edges < best_num_edges)) {
                    best_found = true;
                    best_weight = cur.dist;
                    best_num_edges = cur.num_edges;
                    best_walk.clear();
                    std::uint64_t k = top.key;
                    while (k != s) {
                        const Label &l = labels.at(k);
                        best_walk.emplace_back(l.pred_edge, l.pred_sign);
                        k = l.pred;
                    }
                }
                break;
            }

            if (settled[u] >= 2) {
                continue;
            }
            if (settled[u]++ == 0) {
                touched.push_back(u);
            }

            for (const auto &arc : index.arcs(u)) {
                const std::uint64_t xe = static_cast<std::uint64_t>(x[arc.edge]);
                const std::uint64_t wl = (arc.sign > 0) ? (ul + xe) % modulus : (ul + modulus - xe) % modulus;
                const std::uint64_t wkey = wl * level_stride + arc.other;

                const W c = cur.dist + weights[arc.edge];
                if (best_found && best_weight < c) {
                    continue;
                }
                const std::size_t ne = cur.num_edges + 1;

                auto it = labels.find(wkey);
                if (it == labels.end()) {
                    labels.emplace(wkey, Label { c, ne, top.key, arc.edge, arc.sign });
                } else if (c < it->second.dist || (!(it->second.dist < c) && ne < it->second.num_edges)) {
                    it->second = Label { c, ne, top.key, arc.edge, arc.sign };
                } else {
                    continue;
                }
                queue.push(QueueEntry { c, ne, wkey });
            }
        }
    }

    if (!best_found) {
        return false;
    }

    accumulate_walk(best_walk, cycle);
    cycle_weight = best_weight;
    return true;
}

} // detail

} // parmcb

#endif
