//    Copyright (C) Dimitrios Michail 2019 - 2026.
// Distributed under the Boost Software License, Version 1.0.
//    (See accompanying file LICENSE_1_0.txt or copy at
//          https://www.boost.org/LICENSE_1_0.txt)

#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"

#include <cstdint>
#include <iterator>
#include <list>
#include <random>
#include <vector>

#include <boost/graph/adjacency_list.hpp>
#include <boost/property_map/property_map.hpp>

#include <parmcb/parmcb_approx_sva_directed.hpp>
#include <parmcb/verify.hpp>

#include "directed_oracle.hpp"

using namespace boost;
typedef adjacency_list<vecS, vecS, directedS, no_property, property<edge_weight_t, double> > DiGraph;
typedef adjacency_list<vecS, vecS, bidirectionalS, no_property, property<edge_weight_t, double> > BiGraph;
typedef graph_traits<DiGraph>::edge_descriptor DiEdge;
typedef std::list<std::pair<DiEdge, int>> DiCycle;

template<class G>
static G make_graph(std::size_t n, const std::vector<oracle::EdgeSpec> &edges) {
    G g(n);
    for (const auto &e : edges)
        add_edge(e.s, e.t, e.w, g);
    return g;
}

/*
 * The cycles of a basis must be closed: the sum of the coefficients on the edges entering a vertex, and leaving it,
 * must balance. Returns the total weight of the cycles, computed from the cycles.
 */
template<class G, class Cycles>
static double weight_of_closed_cycles(const G &g, const Cycles &cycles, bool &all_closed) {
    all_closed = true;
    double total = 0.0;
    for (const auto &c : cycles) {
        std::map<std::size_t, int> balance;
        for (const auto &ce : c) {
            balance[source(ce.first, g)] -= ce.second;
            balance[target(ce.first, g)] += ce.second;
            total += get(edge_weight, g, ce.first);
            if (ce.second != 1 && ce.second != -1)
                all_closed = false;
        }
        for (const auto &b : balance)
            if (b.second != 0)
                all_closed = false;
    }
    return total;
}

TEST_CASE("approximate directed basis is a cycle basis, within the approximation bound, for every k") {
    std::mt19937 rng(2026);
    for (int iteration = 0; iteration < 150; iteration++) {
        const std::size_t n = 3 + rng() % 6;
        const std::size_t m = n + rng() % 9;
        auto edges = oracle::random_edges(rng, n, m, false, 6);
        const double exact = oracle::minimum_cycle_basis_weight(n, edges);
        DiGraph g = make_graph<DiGraph>(n, edges);

        for (std::size_t k = 1; k <= 4; k++) {
            std::vector<DiCycle> cycles;
            const double w = parmcb::approx_mcb_sva_directed(g, get(edge_weight, g), k, std::back_inserter(cycles), 0.001, rng());
            INFO("iteration " << iteration << " k=" << k << " n=" << n << " m=" << edges.size());
            CHECK(parmcb::is_directed_cycle_basis(g, cycles));
            CHECK(w >= exact - 1e-9);
            CHECK(w <= (2.0 * k - 1.0) * exact + 1e-9);
            bool closed;
            CHECK(weight_of_closed_cycles(g, cycles, closed) == doctest::Approx(w));
            CHECK(closed);
            if (k == 1) {
                // a 1-spanner keeps every edge, except for the parallel ones: the result is exact
                CHECK(w == doctest::Approx(exact));
            }
        }
    }
}

TEST_CASE("approximate directed basis, every algorithm variation gives a basis within the bound") {
    std::mt19937 rng(7);
    for (int iteration = 0; iteration < 60; iteration++) {
        const std::size_t n = 4 + rng() % 5;
        auto edges = oracle::random_edges(rng, n, n + 2 + rng() % 8, false, 5);
        const double exact = oracle::minimum_cycle_basis_weight(n, edges);
        DiGraph g = make_graph<DiGraph>(n, edges);
        auto weight = get(edge_weight, g);
        const std::size_t k = 1 + rng() % 3;
        const std::uint64_t seed = rng();
        const std::int64_t p = 1000000007;

        std::vector<DiCycle> c[4];
        const double w[4] = {
            parmcb::approx_mcb_sva_directed(g, weight, k, std::back_inserter(c[0]), 0.001, seed),
            parmcb::approx_mcb_sva_directed_fixed_prime(g, weight, k, std::back_inserter(c[1]), p),
            parmcb::approx_mcb_dir_sva_signed_monte_carlo(g, weight, k, std::back_inserter(c[2]), 0.001, seed),
            parmcb::approx_mcb_dir_sva_signed(g, weight, k, p, std::back_inserter(c[3])) };
        for (int i = 0; i < 4; i++) {
            INFO("iteration " << iteration << " variation " << i << " k=" << k);
            CHECK(parmcb::is_directed_cycle_basis(g, c[i]));
            CHECK(w[i] >= exact - 1e-9);
            CHECK(w[i] <= (2.0 * k - 1.0) * exact + 1e-9);
        }
    }
}

TEST_CASE("approximate directed basis with a bidirectional graph type") {
    std::mt19937 rng(21);
    for (int iteration = 0; iteration < 30; iteration++) {
        const std::size_t n = 4 + rng() % 5;
        auto edges = oracle::random_edges(rng, n, n + 2 + rng() % 6, false, 5);
        const double exact = oracle::minimum_cycle_basis_weight(n, edges);
        BiGraph g = make_graph<BiGraph>(n, edges);
        std::vector<std::list<std::pair<graph_traits<BiGraph>::edge_descriptor, int>>> cycles;
        const double w = parmcb::approx_mcb_sva_directed(g, get(edge_weight, g), 2, std::back_inserter(cycles), 0.001, rng());
        CHECK(parmcb::is_directed_cycle_basis(g, cycles));
        CHECK(w >= exact - 1e-9);
        CHECK(w <= 3.0 * exact + 1e-9);
    }
}

TEST_CASE("approximate directed basis of a graph with loops, parallel edges, antiparallel edges and components") {
    // two components, with a loop, parallel and antiparallel edges, and an isolated vertex
    std::vector<oracle::EdgeSpec> edges = {
        { 0, 1, 2 }, { 0, 1, 3 }, { 1, 0, 4 }, { 1, 2, 1 }, { 2, 0, 5 }, { 2, 2, 7 },
        { 3, 4, 1 }, { 4, 5, 1 }, { 5, 3, 1 }, { 3, 5, 9 }, { 4, 4, 2 } };
    DiGraph g = make_graph<DiGraph>(7, edges);
    const double exact = oracle::minimum_cycle_basis_weight(7, edges);
    for (std::size_t k = 1; k <= 3; k++) {
        std::vector<DiCycle> cycles;
        const double w = parmcb::approx_mcb_sva_directed(g, get(edge_weight, g), k, std::back_inserter(cycles), 0.001, 5);
        CHECK(parmcb::is_directed_cycle_basis(g, cycles));
        CHECK(cycles.size() == edges.size() - 7 + 3); // m - n + components
        CHECK(w >= exact - 1e-9);
        CHECK(w <= (2.0 * k - 1.0) * exact + 1e-9);
    }
}

TEST_CASE("approximate directed basis of trivial graphs") {
    {
        DiGraph g(5); // no edges
        std::vector<DiCycle> cycles;
        CHECK(parmcb::approx_mcb_sva_directed(g, get(edge_weight, g), 2, std::back_inserter(cycles), 0.1, 1) == 0.0);
        CHECK(cycles.empty());
    }
    {
        DiGraph g(4); // a tree
        add_edge(0, 1, 1.0, g);
        add_edge(1, 2, 1.0, g);
        add_edge(1, 3, 1.0, g);
        std::vector<DiCycle> cycles;
        CHECK(parmcb::approx_mcb_sva_directed(g, get(edge_weight, g), 2, std::back_inserter(cycles), 0.1, 1) == 0.0);
        CHECK(cycles.empty());
    }
    {
        DiGraph g(1); // a single loop
        add_edge(0, 0, 3.0, g);
        std::vector<DiCycle> cycles;
        CHECK(parmcb::approx_mcb_sva_directed(g, get(edge_weight, g), 2, std::back_inserter(cycles), 0.1, 1) == 3.0);
        REQUIRE(cycles.size() == 1);
        CHECK(cycles.front().size() == 1);
        CHECK(cycles.front().front().second == 1);
    }
}

TEST_CASE("approximate directed basis rejects invalid input") {
    DiGraph g(3);
    add_edge(0, 1, 1.0, g);
    add_edge(1, 2, 1.0, g);
    add_edge(2, 0, 1.0, g);
    std::vector<DiCycle> cycles;
    CHECK_THROWS_AS(parmcb::approx_mcb_sva_directed(g, get(edge_weight, g), 0, std::back_inserter(cycles), 0.1, 1), std::invalid_argument);
    CHECK_THROWS_AS(parmcb::approx_mcb_sva_directed(g, get(edge_weight, g), 2, std::back_inserter(cycles), 1.5, 1), std::invalid_argument);
    CHECK_THROWS_AS(parmcb::approx_mcb_sva_directed_fixed_prime(g, get(edge_weight, g), 2, std::back_inserter(cycles), std::int64_t(15)), std::invalid_argument);

    DiGraph h(3);
    add_edge(0, 1, 1.0, h);
    add_edge(1, 2, -1.0, h);
    add_edge(2, 0, 1.0, h);
    CHECK_THROWS_AS(parmcb::approx_mcb_sva_directed(h, get(edge_weight, h), 2, std::back_inserter(cycles), 0.1, 1), std::invalid_argument);
    DiGraph z(3);
    add_edge(0, 1, 1.0, z);
    add_edge(1, 2, 0.0, z);
    add_edge(2, 0, 1.0, z);
    CHECK_THROWS_AS(parmcb::approx_mcb_sva_directed(z, get(edge_weight, z), 2, std::back_inserter(cycles), 0.1, 1), std::invalid_argument);
    CHECK(cycles.empty());
}

TEST_CASE("approximate directed basis is deterministic for a seed") {
    std::mt19937 rng(3);
    for (int iteration = 0; iteration < 15; iteration++) {
        const std::size_t n = 6 + rng() % 8;
        auto edges = oracle::random_edges(rng, n, n + 4 + rng() % 10, false, 6);
        DiGraph g = make_graph<DiGraph>(n, edges);
        std::vector<DiCycle> a, b;
        const std::uint64_t seed = rng();
        const double w1 = parmcb::approx_mcb_sva_directed(g, get(edge_weight, g), 2, std::back_inserter(a), 0.01, seed);
        const double w2 = parmcb::approx_mcb_sva_directed(g, get(edge_weight, g), 2, std::back_inserter(b), 0.01, seed);
        CHECK(w1 == w2);
        CHECK(a == b);
    }
}

/*
 * Larger graphs, compared with the exact algorithm: the approximation must be a basis, never lighter than the
 * minimum, and within the factor 2k-1. The spanner makes the exact computation much cheaper.
 */
TEST_CASE("approximate directed basis of larger random graphs, compared with the exact algorithm") {
    std::mt19937 rng(99);
    for (int iteration = 0; iteration < 12; iteration++) {
        const std::size_t n = 30 + rng() % 30;
        const std::size_t m = 3 * n + rng() % (3 * n);
        DiGraph g(n);
        for (std::size_t i = 1; i < n; i++)
            add_edge(rng() % i, i, 1.0 + rng() % 9, g);
        for (std::size_t i = n - 1; i < m; i++) {
            std::size_t a = rng() % n, b = rng() % n;
            if (a != b)
                add_edge(a, b, 1.0 + rng() % 9, g);
        }
        std::vector<DiCycle> exact_cycles;
        const double exact = parmcb::mcb_sva_directed(g, get(edge_weight, g), std::back_inserter(exact_cycles), 0.001, rng());
        for (std::size_t k = 1; k <= 3; k++) {
            std::vector<DiCycle> cycles;
            const double w = parmcb::approx_mcb_sva_directed(g, get(edge_weight, g), k, std::back_inserter(cycles), 0.001, rng());
            INFO("iteration " << iteration << " n=" << n << " m=" << num_edges(g) << " k=" << k);
            CHECK(cycles.size() == exact_cycles.size());
            CHECK(parmcb::is_directed_cycle_basis(g, cycles));
            CHECK(w >= exact - 1e-9);
            CHECK(w <= (2.0 * k - 1.0) * exact + 1e-9);
            if (k == 1)
                CHECK(w == doctest::Approx(exact));
        }
    }
}

TEST_CASE("the spanner is smaller than the graph for dense graphs, and the algorithm still gives a basis") {
    // dense graph with many parallel connections: n = 40, m = 600
    std::mt19937 rng(5);
    const std::size_t n = 40;
    DiGraph g(n);
    for (std::size_t i = 1; i < n; i++)
        add_edge(rng() % i, i, 1.0 + rng() % 3, g);
    for (int i = 0; i < 560; i++) {
        std::size_t a = rng() % n, b = rng() % n;
        if (a != b)
            add_edge(a, b, 1.0 + rng() % 3, g);
    }
    typedef parmcb::detail::DirectedApproxSpannerAlgorithm<DiGraph, decltype(get(edge_weight, g)), false> Algo;
    Algo spanner2(g, get(edge_weight, g), 2);
    Algo spanner3(g, get(edge_weight, g), 3);
    MESSAGE("m=" << num_edges(g) << " spanner edges: k=2 " << spanner2.spanner_edges() << ", k=3 " << spanner3.spanner_edges());
    CHECK(spanner2.spanner_edges() + spanner2.non_spanner_edges() == num_edges(g));
    CHECK(spanner2.spanner_edges() >= n - 1);
    CHECK(spanner2.spanner_edges() < num_edges(g) / 2);
    CHECK(spanner3.spanner_edges() <= spanner2.spanner_edges());

    std::vector<DiCycle> cycles;
    const double w = parmcb::approx_mcb_sva_directed(g, get(edge_weight, g), 2, std::back_inserter(cycles), 0.01, 1);
    CHECK(cycles.size() == num_edges(g) - n + 1);
    CHECK(parmcb::is_directed_cycle_basis(g, cycles));
    bool closed;
    CHECK(weight_of_closed_cycles(g, cycles, closed) == doctest::Approx(w));
    CHECK(closed);
}

#ifdef PARMCB_HAVE_TBB
TEST_CASE("parallel approximate directed algorithms give exactly the same result") {
    std::mt19937 rng(17);
    for (int iteration = 0; iteration < 25; iteration++) {
        const std::size_t n = 10 + rng() % 25;
        const std::size_t m = 2 * n + rng() % (2 * n);
        DiGraph g(n);
        for (std::size_t i = 1; i < n; i++)
            add_edge(rng() % i, i, 1.0 + rng() % 7, g);
        for (std::size_t i = n - 1; i < m; i++) {
            std::size_t a = rng() % n, b = rng() % n;
            if (a != b)
                add_edge(a, b, 1.0 + rng() % 7, g);
        }
        auto weight = get(edge_weight, g);
        const std::size_t k = 1 + rng() % 3;
        const std::uint64_t seed = rng();
        const std::int64_t p = 1000000007;

        std::vector<DiCycle> s1, t1, s2, t2, s3, t3, s4, t4;
        CHECK(parmcb::approx_mcb_sva_directed(g, weight, k, std::back_inserter(s1), 0.01, seed) ==
                parmcb::approx_mcb_sva_directed_tbb(g, weight, k, std::back_inserter(t1), 0.01, seed));
        CHECK(parmcb::approx_mcb_sva_directed_fixed_prime(g, weight, k, std::back_inserter(s2), p) ==
                parmcb::approx_mcb_sva_directed_fixed_prime_tbb(g, weight, k, std::back_inserter(t2), p));
        CHECK(parmcb::approx_mcb_dir_sva_signed_monte_carlo(g, weight, k, std::back_inserter(s3), 0.01, seed) ==
                parmcb::approx_mcb_dir_sva_signed_monte_carlo_tbb(g, weight, k, std::back_inserter(t3), 0.01, seed));
        CHECK(parmcb::approx_mcb_dir_sva_signed(g, weight, k, p, std::back_inserter(s4)) ==
                parmcb::approx_mcb_dir_sva_signed_tbb(g, weight, k, p, std::back_inserter(t4)));
        INFO("iteration " << iteration << " k=" << k);
        CHECK(s1 == t1);
        CHECK(s2 == t2);
        CHECK(s3 == t3);
        CHECK(s4 == t4);
        CHECK(parmcb::is_directed_cycle_basis(g, t1));
    }
}
#endif
