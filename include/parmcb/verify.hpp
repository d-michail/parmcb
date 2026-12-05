#ifndef PARMCB_VERIFY_HPP_
#define PARMCB_VERIFY_HPP_

//    Copyright (C) Dimitrios Michail 2019 - 2026.
// Distributed under the Boost Software License, Version 1.0.
//    (See accompanying file LICENSE_1_0.txt or copy at
//          https://www.boost.org/LICENSE_1_0.txt)

#include <cstddef>
#include <cstdint>
#include <map>
#include <vector>

#include <boost/graph/graph_traits.hpp>

#include <parmcb/detail/directed_index.hpp>

/**
 * @file
 * Verification of cycle bases.
 *
 * Note that these functions verify that a collection is a cycle basis. They cannot verify that the
 * basis has minimum weight. For that, compare its weight with the output of a different algorithm.
 */

namespace parmcb {

namespace detail {

template<class Graph>
std::map<typename boost::graph_traits<Graph>::edge_descriptor, std::size_t> number_edges(const Graph &g) {
    std::map<typename boost::graph_traits<Graph>::edge_descriptor, std::size_t> numbering;
    auto er = boost::edges(g);
    for (auto ei = er.first; ei != er.second; ++ei) {
        std::size_t next = numbering.size();
        numbering.emplace(*ei, next);
    }
    return numbering;
}

/**
 * Rank of a matrix modulo a prime number q < 2^31. The rank modulo q is never larger than the rank
 * over the rationals.
 */
inline std::size_t rank_mod_prime(std::vector<std::vector<std::int64_t>> rows, std::int64_t q) {
    auto pow_mod = [q](std::int64_t b, std::int64_t e) {
        std::int64_t r = 1;
        b %= q;
        while (e > 0) {
            if (e & 1)
                r = (r * b) % q;
            b = (b * b) % q;
            e >>= 1;
        }
        return r;
    };

    std::size_t rank = 0;
    const std::size_t columns = rows.empty() ? 0 : rows[0].size();
    for (auto &row : rows) {
        for (auto &v : row) {
            v = ((v % q) + q) % q;
        }
    }
    for (std::size_t c = 0; c < columns && rank < rows.size(); c++) {
        std::size_t pivot = rank;
        while (pivot < rows.size() && rows[pivot][c] == 0)
            pivot++;
        if (pivot == rows.size())
            continue;
        std::swap(rows[rank], rows[pivot]);
        const std::int64_t inv = pow_mod(rows[rank][c], q - 2);
        for (std::size_t r = rank + 1; r < rows.size(); r++) {
            if (rows[r][c] == 0)
                continue;
            const std::int64_t f = (rows[r][c] * inv) % q;
            for (std::size_t k = c; k < columns; k++) {
                rows[r][k] = ((rows[r][k] - f * rows[rank][k]) % q + q) % q;
            }
        }
        rank++;
    }
    return rank;
}

} // detail

/**
 * Check whether a collection of cycles is a basis of the cycle space of an undirected graph over GF(2).
 *
 * @param g an undirected graph
 * @param cycles a range of cycles, each one a range of edges
 * @return true if every element has even degree on every vertex (so it belongs to the cycle space), no edge
 *         appears twice in a cycle, and the cycles are linearly independent and as many as the dimension
 *         of the cycle space.
 */
template<class Graph, class CycleRange>
bool is_undirected_cycle_basis(const Graph &g, const CycleRange &cycles) {
    auto vertex_index = boost::get(boost::vertex_index, g);
    const auto numbering = detail::number_edges(g);
    const std::size_t m = numbering.size();
    const std::size_t words = (m + 63) / 64;

    detail::DirectedIndex<Graph> index(g);

    std::vector<std::pair<std::size_t, std::vector<std::uint64_t>>> basis;
    std::size_t count = 0;
    for (const auto &cycle : cycles) {
        count++;
        std::vector<std::uint64_t> row(words, 0);
        std::vector<std::size_t> degree(boost::num_vertices(g), 0);
        for (const auto &e : cycle) {
            auto it = numbering.find(e);
            if (it == numbering.end())
                return false;
            const std::size_t i = it->second;
            if ((row[i / 64] >> (i % 64)) & 1)
                return false; // repeated edge
            row[i / 64] |= std::uint64_t(1) << (i % 64);
            degree[vertex_index[boost::source(e, g)]]++;
            degree[vertex_index[boost::target(e, g)]]++;
        }
        for (auto d : degree) {
            if (d % 2 != 0)
                return false;
        }

        for (const auto &b : basis) {
            if ((row[b.first / 64] >> (b.first % 64)) & 1) {
                for (std::size_t w = 0; w < words; w++)
                    row[w] ^= b.second[w];
            }
        }
        std::size_t pivot = m;
        for (std::size_t i = 0; i < m && pivot == m; i++) {
            if ((row[i / 64] >> (i % 64)) & 1)
                pivot = i;
        }
        if (pivot == m)
            return false; // linearly dependent
        basis.emplace_back(pivot, std::move(row));
    }
    return count == index.cycle_space_dimension();
}

/**
 * Check whether a collection of cycles is a basis of the cycle space of a directed graph over the rationals.
 *
 * Independence is established by computing the rank modulo large primes. Since the rank modulo a prime
 * is never larger than the rank over the rationals, a positive answer is always correct. A negative answer
 * could in theory be wrong if all primes tried divide a minor, which is practically impossible.
 *
 * @param g a directed graph
 * @param cycles a range of cycles, each one a range of std::pair<Edge,int> where the integer is the
 *        coefficient of the edge (+1 along the edge direction, -1 against it)
 * @return true if every element is a circulation, and the cycles are linearly independent and as many as the
 *         dimension of the cycle space.
 */
template<class Graph, class CycleRange>
bool is_directed_cycle_basis(const Graph &g, const CycleRange &cycles) {
    auto vertex_index = boost::get(boost::vertex_index, g);
    const auto numbering = detail::number_edges(g);
    const std::size_t m = numbering.size();

    detail::DirectedIndex<Graph> index(g);

    std::vector<std::vector<std::int64_t>> rows;
    for (const auto &cycle : cycles) {
        std::vector<std::int64_t> row(m, 0);
        std::vector<std::int64_t> flow(boost::num_vertices(g), 0);
        for (const auto &ce : cycle) {
            auto it = numbering.find(ce.first);
            if (it == numbering.end())
                return false;
            row[it->second] += ce.second;
            flow[vertex_index[boost::target(ce.first, g)]] += ce.second;
            flow[vertex_index[boost::source(ce.first, g)]] -= ce.second;
        }
        for (auto f : flow) {
            if (f != 0)
                return false;
        }
        rows.push_back(std::move(row));
    }

    const std::size_t d = index.cycle_space_dimension();
    if (rows.size() != d)
        return false;
    return detail::rank_mod_prime(rows, 2147483647LL) == d || detail::rank_mod_prime(rows, 2147483629LL) == d;
}

} // parmcb

#endif
