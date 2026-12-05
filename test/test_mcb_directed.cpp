//    Copyright (C) Dimitrios Michail 2019 - 2026.
// Distributed under the Boost Software License, Version 1.0.
//    (See accompanying file LICENSE_1_0.txt or copy at
//          https://www.boost.org/LICENSE_1_0.txt)

#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"

#include <cmath>
#include <iterator>
#include <list>
#include <random>
#include <vector>

#include <boost/graph/adjacency_list.hpp>
#include <boost/property_map/property_map.hpp>

#include <parmcb/parmcb_dir_sva_signed.hpp>
#include <parmcb/parmcb_sva_directed.hpp>
#include <parmcb/verify.hpp>

#include "directed_oracle.hpp"

using namespace boost;
typedef adjacency_list<vecS, vecS, directedS, no_property, property<edge_weight_t, double> > DiGraph;
typedef adjacency_list<vecS, vecS, undirectedS, no_property, property<edge_weight_t, double> > UGraph;
typedef graph_traits<DiGraph>::edge_descriptor DiEdge;
typedef std::list<std::pair<DiEdge, int>> DiCycle;


/*
 * The two variations of the directed algorithm: Dijkstra on a level graph, and first/second shortest paths.
 */
struct LevelGraph {
    template<class G, class WM, class Out>
    static double monte_carlo(const G &g, const WM &wm, Out out, double error, std::uint64_t seed) {
        return parmcb::mcb_sva_directed(g, wm, out, error, seed);
    }
    template<class G, class WM, class Out>
    static double fixed_prime(const G &g, const WM &wm, Out out, std::int64_t p) {
        return parmcb::mcb_sva_directed_fixed_prime(g, wm, out, p);
    }
};

struct PairPaths {
    template<class G, class WM, class Out>
    static double monte_carlo(const G &g, const WM &wm, Out out, double error, std::uint64_t seed) {
        return parmcb::mcb_dir_sva_signed_monte_carlo(g, wm, out, error, seed);
    }
    template<class G, class WM, class Out>
    static double fixed_prime(const G &g, const WM &wm, Out out, std::int64_t p) {
        return parmcb::mcb_dir_sva_signed(g, wm, p, out);
    }
};

static DiGraph build(std::size_t n, const std::vector<oracle::EdgeSpec> &edges) {
    DiGraph g(n);
    for (const auto &e : edges) {
        add_edge(e.s, e.t, e.w, g);
    }
    return g;
}

static double cycles_weight(const DiGraph &g, const std::vector<DiCycle> &cycles) {
    auto weight = get(edge_weight, g);
    double total = 0;
    for (const auto &c : cycles)
        for (const auto &e : c)
            total += std::abs(e.second) * weight[e.first];
    return total;
}

TEST_CASE_TEMPLATE("directed mcb, triangle with chords", Algo, LevelGraph, PairPaths) {
    DiGraph g(4);
    add_edge(0, 1, 1.0, g);
    add_edge(1, 2, 1.0, g);
    add_edge(2, 0, 1.0, g);
    add_edge(0, 2, 5.0, g);
    add_edge(2, 3, 1.0, g);
    add_edge(3, 0, 2.0, g);

    std::vector<DiCycle> cycles;
    double w = Algo::monte_carlo(g, get(edge_weight, g), std::back_inserter(cycles), 0.01, 7);
    CHECK(w == doctest::Approx(13.0));
    CHECK(cycles.size() == 3);
    CHECK(parmcb::is_directed_cycle_basis(g, cycles));
    CHECK(cycles_weight(g, cycles) == doctest::Approx(w));
}

TEST_CASE_TEMPLATE("directed mcb, tree and empty graph have no cycles", Algo, LevelGraph, PairPaths) {
    DiGraph g(5);
    add_edge(0, 1, 1.0, g);
    add_edge(1, 2, 1.0, g);
    add_edge(3, 2, 1.0, g);
    std::vector<DiCycle> cycles;
    CHECK(Algo::monte_carlo(g, get(edge_weight, g), std::back_inserter(cycles), 0.375, 1) == 0.0);
    CHECK(cycles.empty());

    DiGraph empty;
    CHECK(Algo::monte_carlo(empty, get(edge_weight, empty), std::back_inserter(cycles), 0.375, 1) == 0.0);
}

TEST_CASE_TEMPLATE("directed mcb, self loop, parallel and antiparallel edges", Algo, LevelGraph, PairPaths) {
    DiGraph g(3);
    add_edge(0, 0, 4.0, g);
    add_edge(0, 1, 1.0, g);
    add_edge(0, 1, 2.0, g);
    add_edge(1, 0, 3.0, g);
    add_edge(1, 2, 1.0, g);
    std::vector<DiCycle> cycles;
    double w = Algo::monte_carlo(g, get(edge_weight, g), std::back_inserter(cycles), 0.01, 3);
    // loop (4) + {0->1 (1), 0->1 (2)} (3) + {0->1 (1), 1->0 (3)} (4)
    CHECK(w == doctest::Approx(11.0));
    CHECK(parmcb::is_directed_cycle_basis(g, cycles));
}

TEST_CASE_TEMPLATE("directed mcb, non positive weights are rejected", Algo, LevelGraph, PairPaths) {
    DiGraph g(3);
    add_edge(0, 1, 1.0, g);
    add_edge(1, 2, 1.0, g);
    add_edge(2, 0, 0.0, g);
    std::vector<DiCycle> cycles;
    CHECK_THROWS(Algo::monte_carlo(g, get(edge_weight, g), std::back_inserter(cycles), 0.375, 12345));
}

TEST_CASE_TEMPLATE("directed mcb matches brute force on random graphs", Algo, LevelGraph, PairPaths) {
    std::mt19937 rng(20261205);
    for (int iteration = 0; iteration < 400; iteration++) {
        const bool simple = (iteration % 2 == 0);
        const std::size_t n = 2 + rng() % 6;
        const std::size_t m = n + rng() % 8;
        auto edges = oracle::random_edges(rng, n, m, simple, 1 + iteration % 6);

        std::size_t dimension = 0;
        const double expected = oracle::minimum_cycle_basis_weight(n, edges, &dimension);
        DiGraph g = build(n, edges);

        std::vector<DiCycle> cycles;
        const double w = Algo::monte_carlo(g, get(edge_weight, g), std::back_inserter(cycles), 0.01, rng());

        INFO("iteration " << iteration << " n=" << n << " m=" << edges.size());
        CHECK(w == doctest::Approx(expected));
        CHECK(cycles.size() == dimension);
        CHECK(parmcb::is_directed_cycle_basis(g, cycles));
        CHECK(cycles_weight(g, cycles) == doctest::Approx(w));
    }
}

TEST_CASE_TEMPLATE("directed mcb with a fixed prime", Algo, LevelGraph, PairPaths) {
    std::mt19937 rng(99);
    for (int iteration = 0; iteration < 100; iteration++) {
        const std::size_t n = 3 + rng() % 5;
        auto edges = oracle::random_edges(rng, n, n + 2 + rng() % 6, false, 5);
        const double expected = oracle::minimum_cycle_basis_weight(n, edges);
        DiGraph g = build(n, edges);
        std::vector<DiCycle> cycles;
        const double w = Algo::fixed_prime(g, get(edge_weight, g), std::back_inserter(cycles), std::int64_t(1000000007));
        CHECK(w == doctest::Approx(expected));
        CHECK(parmcb::is_directed_cycle_basis(g, cycles));
    }
}

TEST_CASE("verify, undirected cycle basis") {
    UGraph g(4);
    typedef graph_traits<UGraph>::edge_descriptor Edge;
    auto e01 = add_edge(0, 1, 1.0, g).first;
    auto e12 = add_edge(1, 2, 1.0, g).first;
    auto e20 = add_edge(2, 0, 1.0, g).first;
    auto e23 = add_edge(2, 3, 1.0, g).first;
    auto e30 = add_edge(3, 0, 1.0, g).first;

    std::vector<std::vector<Edge>> good { { e01, e12, e20 }, { e20, e23, e30 } };
    CHECK(parmcb::is_undirected_cycle_basis(g, good));

    std::vector<std::vector<Edge>> too_few { { e01, e12, e20 } };
    CHECK(!parmcb::is_undirected_cycle_basis(g, too_few));

    std::vector<std::vector<Edge>> dependent { { e01, e12, e20 }, { e01, e12, e20 } };
    CHECK(!parmcb::is_undirected_cycle_basis(g, dependent));

    std::vector<std::vector<Edge>> not_a_cycle { { e01, e12, e20 }, { e20, e23 } };
    CHECK(!parmcb::is_undirected_cycle_basis(g, not_a_cycle));

    std::vector<std::vector<Edge>> sum_dependent { { e01, e12, e20 }, { e20, e23, e30 }, { e01, e12, e23, e30 } };
    CHECK(!parmcb::is_undirected_cycle_basis(g, sum_dependent));
}
