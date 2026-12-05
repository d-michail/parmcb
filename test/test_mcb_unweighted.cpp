//    Copyright (C) Dimitrios Michail 2019 - 2026.
// Distributed under the Boost Software License, Version 1.0.
//    (See accompanying file LICENSE_1_0.txt or copy at
//          https://www.boost.org/LICENSE_1_0.txt)

#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"

#include <iterator>
#include <list>
#include <map>
#include <random>
#include <set>
#include <vector>

#include <boost/graph/adjacency_list.hpp>
#include <boost/property_map/property_map.hpp>

#include <parmcb/detail/unweighted_signed_bfs.hpp>
#include <parmcb/parmcb_sva_signed.hpp>
#include <parmcb/parmcb_approx_sva_signed_unweighted.hpp>
#include <parmcb/parmcb_sva_signed_unweighted.hpp>
#include <parmcb/verify.hpp>

#include "directed_oracle.hpp"

using namespace boost;
typedef adjacency_list<vecS, vecS, undirectedS, no_property, property<edge_weight_t, int> > UGraph;
typedef adjacency_list<vecS, vecS, directedS, no_property, property<edge_weight_t, int> > DGraph;
typedef adjacency_list<listS, vecS, undirectedS, no_property, property<edge_weight_t, int> > LGraph;

template<class G>
static G make_graph(std::size_t n, const std::vector<oracle::EdgeSpec> &edges) {
    G g(n);
    for (const auto &e : edges)
        add_edge(e.s, e.t, 1, g);
    return g;
}

static std::vector<oracle::EdgeSpec> random_unit_edges(std::mt19937 &rng, std::size_t n, std::size_t m, bool simple) {
    return oracle::random_edges(rng, n, m, simple, 1);
}

template<class G, class Cycles>
static bool cycles_are_closed(const G &g, const Cycles &cycles) {
    for (const auto &c : cycles) {
        std::map<std::size_t, int> degree;
        std::set<typename graph_traits<G>::edge_descriptor> seen;
        for (const auto &e : c) {
            if (!seen.insert(e).second)
                return false; // repeated edge
            if (source(e, g) == target(e, g))
                continue;
            degree[source(e, g)]++;
            degree[target(e, g)]++;
        }
        for (const auto &d : degree)
            if (d.second != 2)
                return false; // not a simple cycle
    }
    return true;
}

TEST_CASE("unweighted minimum cycle basis equals the brute force oracle, on simple graphs") {
    std::mt19937 rng(1);
    for (int iteration = 0; iteration < 200; iteration++) {
        const std::size_t n = 3 + rng() % 7;
        auto edges = random_unit_edges(rng, n, n + rng() % 12, true);
        const double expected = oracle::minimum_cycle_basis_weight_gf2(n, edges);
        UGraph g = make_graph<UGraph>(n, edges);
        std::vector<std::list<graph_traits<UGraph>::edge_descriptor>> cycles;
        const std::size_t w = parmcb::mcb_sva_signed_unweighted(g, std::back_inserter(cycles));
        INFO("iteration " << iteration << " n=" << n << " m=" << edges.size());
        CHECK(static_cast<double>(w) == expected);
        CHECK(parmcb::is_undirected_cycle_basis(g, cycles));
        CHECK(cycles_are_closed(g, cycles));
        std::size_t total = 0;
        for (const auto &c : cycles)
            total += c.size();
        CHECK(total == w);
    }
}

TEST_CASE("unweighted minimum cycle basis equals the brute force oracle, with multiple edges and loops") {
    std::mt19937 rng(2);
    for (int iteration = 0; iteration < 300; iteration++) {
        const std::size_t n = 1 + rng() % 7;
        auto edges = random_unit_edges(rng, n, n + rng() % 12, false);
        const double expected = oracle::minimum_cycle_basis_weight_gf2(n, edges);
        UGraph g = make_graph<UGraph>(n, edges);
        std::vector<std::list<graph_traits<UGraph>::edge_descriptor>> cycles;
        const std::size_t w = parmcb::mcb_sva_signed_unweighted(g, std::back_inserter(cycles));
        INFO("iteration " << iteration << " n=" << n << " m=" << edges.size());
        CHECK(static_cast<double>(w) == expected);
        CHECK(parmcb::is_undirected_cycle_basis(g, cycles));
        CHECK(cycles_are_closed(g, cycles));
    }
}

TEST_CASE("unweighted minimum cycle basis is the same as the weighted one with unit weights") {
    std::mt19937 rng(3);
    for (int iteration = 0; iteration < 40; iteration++) {
        const std::size_t n = 20 + rng() % 60;
        const std::size_t m = n + rng() % (3 * n);
        auto edges = random_unit_edges(rng, n, m, true);
        UGraph g = make_graph<UGraph>(n, edges);
        std::vector<std::list<graph_traits<UGraph>::edge_descriptor>> c0, c1;
        const int w0 = parmcb::mcb_sva_signed(g, get(edge_weight, g), std::back_inserter(c0));
        const std::size_t w1 = parmcb::mcb_sva_signed_unweighted(g, std::back_inserter(c1));
        INFO("iteration " << iteration << " n=" << n << " m=" << edges.size());
        CHECK(static_cast<std::size_t>(w0) == w1);
        CHECK(c0.size() == c1.size());
        CHECK(parmcb::is_undirected_cycle_basis(g, c1));
    }
}

TEST_CASE("unweighted minimum cycle basis of special graphs") {
    {
        UGraph g(5); // no edges
        std::vector<std::list<graph_traits<UGraph>::edge_descriptor>> cycles;
        CHECK(parmcb::mcb_sva_signed_unweighted(g, std::back_inserter(cycles)) == 0);
        CHECK(cycles.empty());
    }
    {
        UGraph g(4); // a tree
        add_edge(0, 1, 1, g);
        add_edge(1, 2, 1, g);
        add_edge(1, 3, 1, g);
        std::vector<std::list<graph_traits<UGraph>::edge_descriptor>> cycles;
        CHECK(parmcb::mcb_sva_signed_unweighted(g, std::back_inserter(cycles)) == 0);
        CHECK(cycles.empty());
    }
    {
        UGraph g(1); // loops
        add_edge(0, 0, 1, g);
        add_edge(0, 0, 1, g);
        std::vector<std::list<graph_traits<UGraph>::edge_descriptor>> cycles;
        CHECK(parmcb::mcb_sva_signed_unweighted(g, std::back_inserter(cycles)) == 2);
        CHECK(cycles.size() == 2);
    }
    {
        UGraph g(2); // three parallel edges
        add_edge(0, 1, 1, g);
        add_edge(0, 1, 1, g);
        add_edge(0, 1, 1, g);
        std::vector<std::list<graph_traits<UGraph>::edge_descriptor>> cycles;
        CHECK(parmcb::mcb_sva_signed_unweighted(g, std::back_inserter(cycles)) == 4);
        CHECK(cycles.size() == 2);
        CHECK(parmcb::is_undirected_cycle_basis(g, cycles));
    }
    {
        // complete graph on 6 vertices: 10 independent cycles, all of them triangles
        UGraph g(6);
        for (int i = 0; i < 6; i++)
            for (int j = i + 1; j < 6; j++)
                add_edge(i, j, 1, g);
        std::vector<std::list<graph_traits<UGraph>::edge_descriptor>> cycles;
        CHECK(parmcb::mcb_sva_signed_unweighted(g, std::back_inserter(cycles)) == 30);
        CHECK(cycles.size() == 10);
        CHECK(parmcb::is_undirected_cycle_basis(g, cycles));
    }
    {
        // cycle graph and a hypercube, where all the cycles of the basis are of the known length
        UGraph g(30);
        for (int i = 0; i < 30; i++)
            add_edge(i, (i + 1) % 30, 1, g);
        std::vector<std::list<graph_traits<UGraph>::edge_descriptor>> cycles;
        CHECK(parmcb::mcb_sva_signed_unweighted(g, std::back_inserter(cycles)) == 30);
        UGraph q(16); // 4-dimensional hypercube, 32 edges, dimension 17, 4-cycles
        for (int v = 0; v < 16; v++)
            for (int b = 0; b < 4; b++)
                if (v < (v ^ (1 << b)))
                    add_edge(v, v ^ (1 << b), 1, q);
        std::vector<std::list<graph_traits<UGraph>::edge_descriptor>> qc;
        CHECK(parmcb::mcb_sva_signed_unweighted(q, std::back_inserter(qc)) == 4 * 17);
    }
}

TEST_CASE("unweighted minimum cycle basis of disconnected graphs") {
    std::mt19937 rng(4);
    for (int iteration = 0; iteration < 60; iteration++) {
        // two components, joined by nothing
        const std::size_t n1 = 3 + rng() % 4, n2 = 3 + rng() % 4;
        auto e1 = random_unit_edges(rng, n1, n1 + rng() % 6, false);
        auto e2 = random_unit_edges(rng, n2, n2 + rng() % 6, false);
        std::vector<oracle::EdgeSpec> edges = e1;
        for (auto e : e2)
            edges.push_back(oracle::EdgeSpec { e.s + n1, e.t + n1, e.w });
        const double expected = oracle::minimum_cycle_basis_weight_gf2(n1 + n2, edges);
        UGraph g = make_graph<UGraph>(n1 + n2, edges);
        std::vector<std::list<graph_traits<UGraph>::edge_descriptor>> cycles;
        CHECK(static_cast<double>(parmcb::mcb_sva_signed_unweighted(g, std::back_inserter(cycles))) == expected);
        CHECK(parmcb::is_undirected_cycle_basis(g, cycles));
    }
}

TEST_CASE("unweighted minimum cycle basis works with other graph types and ignores directions") {
    std::mt19937 rng(5);
    for (int iteration = 0; iteration < 30; iteration++) {
        const std::size_t n = 4 + rng() % 5;
        auto edges = random_unit_edges(rng, n, n + 2 + rng() % 8, false);
        const double expected = oracle::minimum_cycle_basis_weight_gf2(n, edges);
        DGraph d = make_graph<DGraph>(n, edges);
        LGraph l = make_graph<LGraph>(n, edges);
        std::vector<std::list<graph_traits<DGraph>::edge_descriptor>> dc;
        std::vector<std::list<graph_traits<LGraph>::edge_descriptor>> lc;
        CHECK(static_cast<double>(parmcb::mcb_sva_signed_unweighted(d, std::back_inserter(dc))) == expected);
        CHECK(static_cast<double>(parmcb::mcb_sva_signed_unweighted(l, std::back_inserter(lc))) == expected);
    }
}

TEST_CASE("parallel unweighted minimum cycle basis gives exactly the same cycles") {
    std::mt19937 rng(6);
    for (int iteration = 0; iteration < 30; iteration++) {
        const std::size_t n = 10 + rng() % 90;
        const std::size_t m = n + rng() % (3 * n);
        auto edges = random_unit_edges(rng, n, m, false);
        UGraph g = make_graph<UGraph>(n, edges);
        std::vector<std::list<graph_traits<UGraph>::edge_descriptor>> a, b;
        const std::size_t w1 = parmcb::mcb_sva_signed_unweighted(g, std::back_inserter(a));
#ifdef PARMCB_HAVE_TBB
        const std::size_t w2 = parmcb::mcb_sva_signed_unweighted_tbb(g, std::back_inserter(b));
        INFO("iteration " << iteration << " n=" << n << " m=" << edges.size());
        CHECK(w1 == w2);
        CHECK(a == b);
#else
        (void) w1;
#endif
    }
}

TEST_CASE("approximate unweighted basis is a basis within the approximation bound, for every k") {
    std::mt19937 rng(7);
    for (int iteration = 0; iteration < 150; iteration++) {
        const std::size_t n = 3 + rng() % 6;
        auto edges = random_unit_edges(rng, n, n + rng() % 10, false);
        const double exact = oracle::minimum_cycle_basis_weight_gf2(n, edges);
        UGraph g = make_graph<UGraph>(n, edges);
        for (std::size_t k = 1; k <= 4; k++) {
            std::vector<std::list<graph_traits<UGraph>::edge_descriptor>> cycles;
            const std::size_t w = parmcb::approx_mcb_sva_signed_unweighted(g, k, std::back_inserter(cycles));
            INFO("iteration " << iteration << " k=" << k << " n=" << n << " m=" << edges.size());
            CHECK(parmcb::is_undirected_cycle_basis(g, cycles));
            CHECK(cycles_are_closed(g, cycles));
            CHECK(static_cast<double>(w) >= exact);
            CHECK(static_cast<double>(w) <= (2.0 * k - 1.0) * exact);
            std::size_t total = 0;
            for (const auto &c : cycles)
                total += c.size();
            CHECK(total == w);
            if (k == 1)
                CHECK(static_cast<double>(w) == exact);
        }
    }
}

TEST_CASE("approximate unweighted basis of larger graphs, compared with the exact algorithm") {
    std::mt19937 rng(8);
    for (int iteration = 0; iteration < 15; iteration++) {
        const std::size_t n = 50 + rng() % 150;
        const std::size_t m = 3 * n + rng() % (4 * n);
        auto edges = random_unit_edges(rng, n, m, true);
        UGraph g = make_graph<UGraph>(n, edges);
        std::vector<std::list<graph_traits<UGraph>::edge_descriptor>> exact_cycles;
        const std::size_t exact = parmcb::mcb_sva_signed_unweighted(g, std::back_inserter(exact_cycles));
        for (std::size_t k = 1; k <= 3; k++) {
            std::vector<std::list<graph_traits<UGraph>::edge_descriptor>> cycles;
            const std::size_t w = parmcb::approx_mcb_sva_signed_unweighted(g, k, std::back_inserter(cycles));
            INFO("iteration " << iteration << " n=" << n << " m=" << edges.size() << " k=" << k);
            CHECK(cycles.size() == exact_cycles.size());
            CHECK(parmcb::is_undirected_cycle_basis(g, cycles));
            CHECK(w >= exact);
            CHECK(w <= (2 * k - 1) * exact);
            if (k == 1)
                CHECK(w == exact);
#ifdef PARMCB_HAVE_TBB
            std::vector<std::list<graph_traits<UGraph>::edge_descriptor>> par;
            CHECK(parmcb::approx_mcb_sva_signed_unweighted_tbb(g, k, std::back_inserter(par)) == w);
            CHECK(par == cycles);
#endif
        }
    }
}

TEST_CASE("approximate unweighted basis rejects k = 0") {
    UGraph g(3);
    add_edge(0, 1, 1, g);
    add_edge(1, 2, 1, g);
    add_edge(2, 0, 1, g);
    std::vector<std::list<graph_traits<UGraph>::edge_descriptor>> cycles;
    CHECK_THROWS_AS(parmcb::approx_mcb_sva_signed_unweighted(g, 0, std::back_inserter(cycles)), std::invalid_argument);
}

/*
 * The search of the signed graph is compared directly with a simple breadth first search from one endpoint.
 */
static long reference_distance(const parmcb::detail::DirectedIndex<UGraph> &index, std::size_t s, int s_sign,
        std::size_t t, int t_sign, const std::vector<std::uint32_t> &rank, std::uint32_t hidden_from) {
    const std::size_t n = index.num_vertices();
    std::vector<long> dist(2 * n, -1);
    std::vector<std::size_t> queue { 2 * s + s_sign };
    dist[2 * s + s_sign] = 0;
    for (std::size_t head = 0; head < queue.size(); head++) {
        const std::size_t u2 = queue[head];
        for (const auto &arc : index.arcs(u2 >> 1)) {
            const std::uint32_t r = rank[arc.edge];
            if (r != parmcb::detail::UnweightedSignedBfs::NOT_SIGNED && r >= hidden_from)
                continue;
            const std::size_t sign = (u2 & 1) ^ (r != parmcb::detail::UnweightedSignedBfs::NOT_SIGNED ? 1 : 0);
            const std::size_t w2 = 2 * arc.other + sign;
            if (dist[w2] < 0) {
                dist[w2] = dist[u2] + 1;
                queue.push_back(w2);
            }
        }
    }
    return dist[2 * t + t_sign];
}

TEST_CASE("search of the signed graph finds shortest paths, for any signs, hidden edges and length limits") {
    std::mt19937 rng(11);
    std::size_t found_paths = 0, bounded_out = 0;
    for (int iteration = 0; iteration < 400; iteration++) {
        const std::size_t n = 4 + rng() % 16;
        auto edges = random_unit_edges(rng, n, n + rng() % (2 * n), false);
        UGraph g = make_graph<UGraph>(n, edges);
        parmcb::detail::DirectedIndex<UGraph> index(g);
        parmcb::detail::UnweightedSignedBfs bfs(index);

        std::vector<std::uint32_t> rank(index.num_edges(), parmcb::detail::UnweightedSignedBfs::NOT_SIGNED);
        std::uint32_t signed_count = 0;
        for (std::size_t e = 0; e < rank.size(); e++)
            if (rng() % 3 == 0)
                rank[e] = signed_count++;

        for (int query = 0; query < 25; query++) {
            const std::size_t s = rng() % n, t = rng() % n;
            const int s_sign = rng() % 2, t_sign = rng() % 2;
            // with the same vertex as both endpoints the path is a closed walk, which may repeat an edge
            if (s == t)
                continue;
            const std::uint32_t hidden_from = (rng() % 2) ? static_cast<std::uint32_t>(parmcb::detail::UnweightedSignedBfs::NOT_SIGNED)
                    : static_cast<std::uint32_t>(rng() % (signed_count + 1));
            const long expected = reference_distance(index, s, s_sign, t, t_sign, rank, hidden_from);
            std::size_t max_len = (rng() % 3 == 0) ? static_cast<std::size_t>(rng() % 8) : (std::numeric_limits<std::size_t>::max)();

            std::vector<std::size_t> path;
            const bool found = bfs.search(index, s, s_sign, t, t_sign, rank, hidden_from, max_len, path);
            INFO("iteration " << iteration << " query " << query << " n=" << n << " expected=" << expected << " max_len=" << max_len);
            if (expected >= 0 && static_cast<std::size_t>(expected) <= max_len) {
                // the shortest path may use an edge in both directions: then it is not reported
                if (found) {
                    CHECK(static_cast<long>(path.size()) == expected);
                    found_paths++;
                }
            } else {
                CHECK(!found);
                bounded_out++;
            }
        }
    }
    // the test is meaningful if most of the queries find a path
    CHECK(found_paths > 1500);
    CHECK(bounded_out > 100);
}
