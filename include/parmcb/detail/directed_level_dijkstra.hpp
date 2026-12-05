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
#include <stdexcept>
#include <unordered_map>
#include <utility>
#include <vector>

#include <parmcb/detail/directed_index.hpp>
#include <parmcb/profile.hpp>
#include <parmcb/detail/directed_search.hpp>
#include <parmcb/detail/prime.hpp>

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
 * Ties in the weight are broken in favor of the cycle with the fewest edges, and then of the one found from the
 * smallest source vertex. The result is the same whether the searches from the different sources are executed
 * sequentially or in parallel.
 *
 * @tparam Parallel execute the searches from different sources in parallel using TBB
 *
 * @param index the graph index
 * @param weights positive edge weights, indexed by edge number
 * @param x the vector, indexed by edge number, with values in [0,p)
 * @param p a prime number, with p * n small enough to fit in 64 bits
 * @param cycle output, the coefficient (edge number, +-1) of every edge of the cycle
 * @param cycle_weight output, the weight of the cycle
 * @return true if a cycle was found, false otherwise
 */
template<bool Parallel = false, class Graph, class W, class P>
bool shortest_nonorthogonal_cycle(const DirectedIndex<Graph> &index, const std::vector<W> &weights,
        const std::vector<P> &x, const P &p, std::vector<std::pair<std::size_t, int>> &cycle, W &cycle_weight) {

    /*
     * A vertex of the graph with p levels, ordered by level and then by vertex.
     */
    struct Key {
        std::uint64_t level;
        std::uint64_t vertex;
        bool operator==(const Key &o) const {
            return level == o.level && vertex == o.vertex;
        }
        bool operator!=(const Key &o) const {
            return !(*this == o);
        }
        bool operator>(const Key &o) const {
            return level != o.level ? level > o.level : vertex > o.vertex;
        }
    };

    struct KeyHash {
        std::size_t operator()(const Key &k) const {
            std::uint64_t h = k.level * 0x9E3779B97F4A7C15ULL;
            h ^= k.vertex + 0x7F4A7C15ULL + (h << 6) + (h >> 2);
            return static_cast<std::size_t>(h);
        }
    };

    struct Label {
        W dist;
        std::size_t num_edges;
        Key pred;
        std::size_t pred_edge;
        int pred_sign;
    };

    struct QueueEntry {
        W dist;
        std::size_t num_edges;
        Key key;
        bool operator>(const QueueEntry &o) const {
            if (dist < o.dist)
                return false;
            if (o.dist < dist)
                return true;
            if (num_edges != o.num_edges)
                return num_edges > o.num_edges;
            // total order, so that the order of extraction does not depend on the layout of the heap
            return key > o.key;
        }
    };

    // levels are numbers modulo p, and sums of two of them must not overflow
    if (!(p >= 2) || !(static_cast<long double>(p) < static_cast<long double>(absolute_max_prime()))) {
        throw std::invalid_argument("p must be a prime number smaller than 2^62");
    }

    const std::uint64_t n = index.num_vertices();
    const std::uint64_t modulus = static_cast<std::uint64_t>(p);
    SharedBound<W> bound;

    /*
     * Searches from the sources in [begin,end). Returns the best candidate among them.
     */
    auto search_range = [&](std::size_t begin, std::size_t end) {
        DirectedCandidate<W> best;
        PARMCB_LOCAL_COUNTERS(counters);

        std::vector<unsigned char> settled(n, 0);
        std::vector<std::size_t> touched;
        std::unordered_map<Key, Label, KeyHash> labels;
        std::priority_queue<QueueEntry, std::vector<QueueEntry>, std::greater<QueueEntry>> queue;

        for (std::uint64_t s = begin; s < end; s++) {
            PARMCB_LOCAL_COUNT(counters, COUNTER_SEARCHES, 1);
            labels.clear();
            queue = decltype(queue)();
            for (auto v : touched) {
                settled[v] = 0;
            }
            touched.clear();

            const Key source_key { 0, s };
            labels[source_key] = Label { W(), 0, source_key, 0, 0 };
            queue.push(QueueEntry { W(), 0, source_key });

            while (!queue.empty()) {
                const QueueEntry top = queue.top();
                queue.pop();

                const Label cur = labels.at(top.key);
                if (top.dist != cur.dist || top.num_edges != cur.num_edges) {
                    continue; // stale entry
                }

                const std::uint64_t u = top.key.vertex;
                const std::uint64_t ul = top.key.level;

                if (u == s && ul != 0) {
                    // found shortest closed walk from (s,0) to (s,l), l != 0
                    DirectedCandidate<W> found;
                    found.found = true;
                    found.weight = cur.dist;
                    found.num_edges = cur.num_edges;
                    found.source = s;
                    bound.improve(found.weight);
                    if (candidate_less(found, best)) {
                        Key k = top.key;
                        while (k != source_key) {
                            const Label &l = labels.at(k);
                            found.walk.emplace_back(l.pred_edge, l.pred_sign);
                            k = l.pred;
                        }
                        best = std::move(found);
                    }
                    break;
                }

                if (settled[u] >= 2) {
                    continue;
                }
                if (settled[u]++ == 0) {
                    touched.push_back(u);
                }

                PARMCB_LOCAL_COUNT(counters, COUNTER_ARCS_SCANNED, index.arcs(u).size());

                for (const auto &arc : index.arcs(u)) {
                    const std::uint64_t xe = static_cast<std::uint64_t>(x[arc.edge]);
                    const std::uint64_t wl = (arc.sign > 0) ? (ul + xe) % modulus : (ul + modulus - xe) % modulus;
                    const Key wkey { wl, arc.other };

                    const W c = cur.dist + weights[arc.edge];
                    if (bound.exceeds(c)) {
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
        return best;
    };

    DirectedCandidate<W> best = best_over_sources<Parallel, W>(n, search_range);
    if (!best.found) {
        return false;
    }
    accumulate_walk(best.walk, cycle);
    cycle_weight = best.weight;
    return true;
}

} // detail

} // parmcb

#endif
