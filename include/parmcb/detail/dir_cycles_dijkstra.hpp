#ifndef PARMCB_DETAIL_DIR_CYCLES_DIJKSTRA_HPP_
#define PARMCB_DETAIL_DIR_CYCLES_DIJKSTRA_HPP_

//    Copyright (C) Dimitrios Michail 2019 - 2026.
// Distributed under the Boost Software License, Version 1.0.
//    (See accompanying file LICENSE_1_0.txt or copy at
//          https://www.boost.org/LICENSE_1_0.txt)

#include <cstddef>
#include <functional>
#include <queue>
#include <utility>
#include <vector>

#include <parmcb/detail/directed_index.hpp>
#include <parmcb/profile.hpp>
#include <parmcb/detail/directed_search.hpp>

namespace parmcb {

namespace detail {

/**
 * Find a shortest cycle (in the sense of the underlying undirected graph, where every edge may be
 * traversed in both directions) which is not orthogonal to a vector x in Z_p^m, using first and second
 * shortest paths.
 *
 * The residue of a walk is its inner product with x modulo p, where an edge traversed against its
 * direction counts negatively. From every source vertex s we compute for every vertex v
 *   - the first path: a shortest walk from s to v, and
 *   - the second path: a shortest walk from s to v whose residue differs from that of the first path.
 *
 * A shortest cycle with non-zero residue consists of an edge e=(u,s) and a shortest walk from s to u such that
 * the residue of the closed walk is non-zero. That walk is either the first path of u, or, if closing the
 * first path gives zero residue, the second path of u. Walks which return to s never need to be considered,
 * as a closed walk containing a non-zero closed sub-walk cannot be a shortest one.
 *
 * Second paths satisfy a simple recurrence over the last edge a=(w,v) of the path. If the first path of w extended by
 * a has a residue different from the first path of v, then that extension is a candidate. Otherwise the second path
 * of w extended by a is, as its residue differs from that of the first path of w. This allows computing all second
 * paths with a single Dijkstra search, initialized by the first kind of candidates.
 *
 * Among cycles of equal weight the one found from the smallest source vertex is returned. The result is the same
 * whether the searches from the different sources are executed sequentially or in parallel.
 *
 * @tparam Parallel execute the searches from different sources in parallel using TBB
 * @param index the graph index
 * @param weights positive edge weights, indexed by edge number
 * @param x the vector, indexed by edge number, with values in [0,p)
 * @param p a prime number
 * @param cycle output, the coefficient (edge number, +-1) of every edge of the cycle
 * @param cycle_weight output, the weight of the cycle
 * @return true if a cycle was found, false otherwise
 */
template<bool Parallel = false, class Graph, class W, class P>
bool shortest_nonorthogonal_cycle_pair_paths(const DirectedIndex<Graph> &index, const std::vector<W> &weights,
        const std::vector<P> &x, const P &p, std::vector<std::pair<std::size_t, int>> &cycle, W &cycle_weight) {

    struct Label {
        bool reached = false;
        W dist = W();
        P residue = P();
        std::size_t pred_vertex = 0;
        int pred_level = 1;
        std::size_t pred_edge = 0;
        int pred_sign = 0;
    };

    struct QueueEntry {
        W dist;
        std::size_t vertex;
        bool operator>(const QueueEntry &o) const {
            if (dist < o.dist)
                return false;
            if (o.dist < dist)
                return true;
            // total order, so that the order of extraction does not depend on the layout of the heap
            return vertex > o.vertex;
        }
    };
    typedef std::priority_queue<QueueEntry, std::vector<QueueEntry>, std::greater<QueueEntry>> Queue;

    const std::size_t n = index.num_vertices();

    // residue of a walk extended by a traversal of an edge
    auto extend = [&p](const P &residue, int sign, const P &xe) -> P {
        return (sign > 0) ? P((residue + xe) % p) : P((residue + p - xe) % p);
    };

    /*
     * Searches from the sources in [begin,end). Returns the best candidate among them.
     */
    auto search_range = [&](std::size_t begin, std::size_t end) {
        DirectedCandidate<W> best;
        PARMCB_LOCAL_COUNTERS(counters);
        std::vector<Label> first(n), second(n);
        std::vector<char> settled(n);

        for (std::size_t s = begin; s < end; s++) {
            PARMCB_LOCAL_COUNT(counters, COUNTER_SEARCHES, 1);
            std::fill(first.begin(), first.end(), Label());
            std::fill(second.begin(), second.end(), Label());

            /*
             * First paths
             */
            std::fill(settled.begin(), settled.end(), 0);
            {
                Queue queue;
                first[s].reached = true;
                queue.push(QueueEntry { W(), s });
                while (!queue.empty()) {
                    const QueueEntry top = queue.top();
                    queue.pop();
                    const std::size_t u = top.vertex;
                    if (settled[u])
                        continue;
                    settled[u] = 1;

                    PARMCB_LOCAL_COUNT(counters, COUNTER_ARCS_SCANNED, index.arcs(u).size());

                    for (const auto &arc : index.arcs(u)) {
                        const std::size_t y = arc.other;
                        if (y == s || settled[y])
                            continue;
                        const W c = first[u].dist + weights[arc.edge];
                        if (!first[y].reached || c < first[y].dist) {
                            Label &l = first[y];
                            l.reached = true;
                            l.dist = c;
                            l.residue = extend(first[u].residue, arc.sign, x[arc.edge]);
                            l.pred_vertex = u;
                            l.pred_level = 1;
                            l.pred_edge = arc.edge;
                            l.pred_sign = arc.sign;
                            queue.push(QueueEntry { c, y });
                        }
                    }
                }
            }

            /*
             * Second paths
             */
            std::fill(settled.begin(), settled.end(), 0);
            {
                Queue queue;
                // candidates whose last edge continues a first path
                for (std::size_t y = 0; y < n; y++) {
                    if (y == s || !first[y].reached)
                        continue;
                    PARMCB_LOCAL_COUNT(counters, COUNTER_ARCS_SCANNED, index.arcs(y).size());
                    for (const auto &back : index.arcs(y)) {
                        // back is a traversal y -> w, the path uses it in the other direction
                        const std::size_t w = back.other;
                        if (!first[w].reached)
                            continue;
                        const int sign = -back.sign;
                        const P r = extend(first[w].residue, sign, x[back.edge]);
                        if (r == first[y].residue)
                            continue;
                        const W c = first[w].dist + weights[back.edge];
                        if (!second[y].reached || c < second[y].dist) {
                            Label &l = second[y];
                            l.reached = true;
                            l.dist = c;
                            l.residue = r;
                            l.pred_vertex = w;
                            l.pred_level = 1;
                            l.pred_edge = back.edge;
                            l.pred_sign = sign;
                        }
                    }
                    if (second[y].reached) {
                        queue.push(QueueEntry { second[y].dist, y });
                    }
                }

                while (!queue.empty()) {
                    const QueueEntry top = queue.top();
                    queue.pop();
                    const std::size_t v = top.vertex;
                    if (settled[v] || second[v].dist < top.dist)
                        continue;
                    settled[v] = 1;

                    PARMCB_LOCAL_COUNT(counters, COUNTER_ARCS_SCANNED, index.arcs(v).size());

                    for (const auto &arc : index.arcs(v)) {
                        const std::size_t y = arc.other;
                        if (y == s || settled[y] || !first[y].reached)
                            continue;
                        const P r = extend(second[v].residue, arc.sign, x[arc.edge]);
                        if (r == first[y].residue)
                            continue;
                        const W c = second[v].dist + weights[arc.edge];
                        if (!second[y].reached || c < second[y].dist) {
                            Label &l = second[y];
                            l.reached = true;
                            l.dist = c;
                            l.residue = r;
                            l.pred_vertex = v;
                            l.pred_level = 2;
                            l.pred_edge = arc.edge;
                            l.pred_sign = arc.sign;
                            queue.push(QueueEntry { c, y });
                        }
                    }
                }
            }

            /*
             * Close the paths with an edge u -> s
             */
            PARMCB_LOCAL_COUNT(counters, COUNTER_ARCS_SCANNED, index.arcs(s).size());
            for (const auto &arc : index.arcs(s)) {
                if (arc.sign != -1)
                    continue; // only edges having s as target, each edge is considered once
                const std::size_t u = arc.other;
                const P xe = x[arc.edge];
                for (int level = 1; level <= 2; level++) {
                    const Label &l = (level == 1) ? first[u] : second[u];
                    if (!l.reached)
                        continue;
                    if (extend(l.residue, +1, xe) == 0)
                        continue;
                    const W c = l.dist + weights[arc.edge];
                    if (best.found && !(c < best.weight))
                        continue;

                    best.found = true;
                    best.weight = c;
                    best.num_edges = 0;
                    best.source = s;
                    best.walk.clear();
                    std::size_t v = u;
                    int lvl = level;
                    while (!(v == s && lvl == 1)) {
                        const Label &pl = (lvl == 1) ? first[v] : second[v];
                        best.walk.emplace_back(pl.pred_edge, pl.pred_sign);
                        v = pl.pred_vertex;
                        lvl = pl.pred_level;
                    }
                    best.walk.emplace_back(arc.edge, +1);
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
