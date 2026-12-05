#ifndef PARMCB_TEST_DIRECTED_ORACLE_HPP_
#define PARMCB_TEST_DIRECTED_ORACLE_HPP_

//    Copyright (C) Dimitrios Michail 2019 - 2026.
// Distributed under the Boost Software License, Version 1.0.
//    (See accompanying file LICENSE_1_0.txt or copy at
//          https://www.boost.org/LICENSE_1_0.txt)

/*
 * Brute force oracle for the minimum cycle basis of a directed graph (cycles are vectors over Q).
 * It enumerates all simple cycles of the underlying undirected multigraph and builds a minimum
 * basis with the greedy algorithm (cycle bases form a matroid). Exponential, for tiny graphs only.
 * Independence is tested modulo a large prime. For the tiny graphs of the tests all minors are far
 * smaller than the prime, hence the test is exact.
 */

#include <algorithm>
#include <cstdint>
#include <random>
#include <set>
#include <vector>

#include <boost/graph/adjacency_list.hpp>

namespace oracle {

struct EdgeSpec {
    std::size_t s, t;
    double w;
};

struct Cycle {
    double weight;
    std::vector<std::int64_t> row; // coefficient per edge
};

class Enumerator {
public:
    Enumerator(std::size_t n, const std::vector<EdgeSpec> &edges) :
            n(n), edges(edges), incident(n), visited(n, false) {
        for (std::size_t i = 0; i < edges.size(); i++) {
            incident[edges[i].s].push_back(i);
            if (edges[i].t != edges[i].s)
                incident[edges[i].t].push_back(i);
        }
    }

    std::vector<Cycle> run() {
        for (std::size_t i = 0; i < edges.size(); i++) {
            if (edges[i].s == edges[i].t) {
                std::vector<std::pair<std::size_t, int>> loop { { i, 1 } };
                record(loop);
            }
        }
        for (start = 0; start < n; start++) {
            std::fill(visited.begin(), visited.end(), false);
            visited[start] = true;
            path.clear();
            dfs(start);
        }
        return cycles;
    }

private:
    void dfs(std::size_t u) {
        for (auto ei : incident[u]) {
            const EdgeSpec &e = edges[ei];
            if (e.s == e.t)
                continue;
            if (!path.empty() && path.back().first == ei)
                continue;
            const bool forward = (e.s == u);
            const std::size_t v = forward ? e.t : e.s;
            if (v < start)
                continue;
            if (v == start) {
                if (path.size() >= 1 && !(path.size() == 1 && path[0].first == ei)) {
                    auto closed = path;
                    closed.emplace_back(ei, forward ? 1 : -1);
                    record(closed);
                }
                continue;
            }
            if (visited[v])
                continue;
            visited[v] = true;
            path.emplace_back(ei, forward ? 1 : -1);
            dfs(v);
            path.pop_back();
            visited[v] = false;
        }
    }

    void record(const std::vector<std::pair<std::size_t, int>> &c) {
        std::set<std::size_t> key;
        for (auto &e : c)
            key.insert(e.first);
        if (!seen.insert(key).second)
            return;
        Cycle cycle;
        cycle.weight = 0;
        cycle.row.assign(edges.size(), 0);
        for (auto &e : c) {
            cycle.row[e.first] += e.second;
            cycle.weight += edges[e.first].w;
        }
        cycles.push_back(cycle);
    }

    std::size_t n;
    const std::vector<EdgeSpec> &edges;
    std::vector<std::vector<std::size_t>> incident;
    std::vector<bool> visited;
    std::vector<std::pair<std::size_t, int>> path;
    std::size_t start = 0;
    std::set<std::set<std::size_t>> seen;
    std::vector<Cycle> cycles;
};

inline double minimum_cycle_basis_weight(std::size_t n, const std::vector<EdgeSpec> &edges, std::size_t *dimension = nullptr) {
    const std::int64_t q = 1000000007LL;
    auto cycles = Enumerator(n, edges).run();
    std::stable_sort(cycles.begin(), cycles.end(), [](const Cycle &a, const Cycle &b) {
        return a.weight < b.weight;
    });

    auto pow_mod = [q](std::int64_t b, std::int64_t e) {
        std::int64_t r = 1;
        b %= q;
        while (e > 0) {
            if (e & 1)
                r = r * b % q;
            b = b * b % q;
            e >>= 1;
        }
        return r;
    };

    std::vector<std::pair<std::size_t, std::vector<std::int64_t>>> echelon;
    double total = 0;
    for (auto &c : cycles) {
        std::vector<std::int64_t> row(c.row.size());
        for (std::size_t i = 0; i < row.size(); i++)
            row[i] = ((c.row[i] % q) + q) % q;
        for (auto &e : echelon) {
            if (row[e.first] != 0) {
                const std::int64_t f = row[e.first];
                for (std::size_t i = 0; i < row.size(); i++)
                    row[i] = ((row[i] - f * e.second[i]) % q + q) % q;
            }
        }
        std::size_t pivot = row.size();
        for (std::size_t i = 0; i < row.size() && pivot == row.size(); i++)
            if (row[i] != 0)
                pivot = i;
        if (pivot == row.size())
            continue;
        const std::int64_t inv = pow_mod(row[pivot], q - 2);
        for (auto &v : row)
            v = v * inv % q;
        echelon.emplace_back(pivot, row);
        total += c.weight;
    }
    if (dimension)
        *dimension = echelon.size();
    return total;
}

/**
 * Random directed graph on n vertices with m edges and integer weights in [1,max_weight].
 */
inline std::vector<EdgeSpec> random_edges(std::mt19937 &rng, std::size_t n, std::size_t m, bool simple, int max_weight) {
    std::vector<EdgeSpec> edges;
    std::set<std::pair<std::size_t, std::size_t>> used;
    std::uniform_int_distribution<std::size_t> vertex(0, n - 1);
    std::uniform_int_distribution<int> weight(1, max_weight);
    std::size_t attempts = 0;
    while (edges.size() < m && attempts++ < 50 * m) {
        std::size_t s = vertex(rng), t = vertex(rng);
        if (simple) {
            if (s == t)
                continue;
            // no parallel and no antiparallel edges
            if (used.count({ s, t }) || used.count({ t, s }))
                continue;
            used.insert({ s, t });
        }
        edges.push_back(EdgeSpec { s, t, static_cast<double>(weight(rng)) });
    }
    return edges;
}

/**
 * Weight of a minimum cycle basis of an undirected graph, whose cycle space is over GF(2). Greedy algorithm over the
 * simple cycles. The basis can be different from the one of the directed version of the problem, which is over Q.
 */
inline double minimum_cycle_basis_weight_gf2(std::size_t n, const std::vector<EdgeSpec> &edges, std::size_t *dimension = nullptr) {
    auto cycles = Enumerator(n, edges).run();
    std::stable_sort(cycles.begin(), cycles.end(), [](const Cycle &a, const Cycle &b) {
        return a.weight < b.weight;
    });

    const std::size_t m = edges.size();
    // rows reduced against a basis with pivots
    std::vector<std::vector<unsigned char>> basis;
    std::vector<std::size_t> pivot;
    double total = 0.0;
    std::size_t taken = 0;
    for (const auto &c : cycles) {
        std::vector<unsigned char> row(m);
        for (std::size_t i = 0; i < m; i++)
            row[i] = static_cast<unsigned char>(c.row[i] & 1);
        for (std::size_t b = 0; b < basis.size(); b++) {
            if (row[pivot[b]]) {
                for (std::size_t i = 0; i < m; i++)
                    row[i] ^= basis[b][i];
            }
        }
        std::size_t p = 0;
        while (p < m && !row[p])
            p++;
        if (p == m)
            continue;
        basis.push_back(row);
        pivot.push_back(p);
        total += c.weight;
        taken++;
    }
    if (dimension)
        *dimension = taken;
    return total;
}

} // oracle

#endif
