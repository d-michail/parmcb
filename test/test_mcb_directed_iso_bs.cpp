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
#include <set>
#include <vector>

#include <boost/graph/adjacency_list.hpp>
#include <boost/property_map/property_map.hpp>

#include <parmcb/parmcb_sva_directed.hpp>
#include <parmcb/parmcb_sva_directed_iso_bs.hpp>
#include <parmcb/verify.hpp>

#include "directed_oracle.hpp"

using namespace boost;
typedef adjacency_list<vecS, vecS, directedS, no_property, property<edge_weight_t, double> > DiGraph;
typedef adjacency_list<vecS, vecS, bidirectionalS, no_property, property<edge_weight_t, double> > BiGraph;
typedef graph_traits<DiGraph>::edge_descriptor DiEdge;
typedef std::list<std::pair<DiEdge, int>> DiCycle;

template<class G>
static G build(std::size_t n, const std::vector<oracle::EdgeSpec> &edges) {
    G g(n);
    for (const auto &e : edges) {
        add_edge(e.s, e.t, e.w, g);
    }
    return g;
}

template<class G, class C>
static double cycles_weight(const G &g, const std::vector<C> &cycles) {
    auto weight = get(edge_weight, g);
    double total = 0;
    for (const auto &c : cycles)
        for (const auto &e : c)
            total += std::abs(e.second) * weight[e.first];
    return total;
}

/*
 * The weight of the oracle is the minimum, and the algorithm is correct with the probability asked for, which is so
 * high here that a failure means a bug.
 */
TEST_CASE("directed binary search, simple graphs against the oracle") {
    std::mt19937 rng(51);
    for (int iteration = 0; iteration < 150; iteration++) {
        const std::size_t n = 3 + rng() % 6;
        auto edges = oracle::random_edges(rng, n, n + rng() % 10, true, 6);
        const double expected = oracle::minimum_cycle_basis_weight(n, edges);
        DiGraph g = build<DiGraph>(n, edges);
        std::vector<DiCycle> cycles;
        const double w = parmcb::mcb_sva_directed_iso_binary_search(g, get(edge_weight, g), std::back_inserter(cycles),
                1e-9, rng());
        INFO("iteration " << iteration << " n=" << n << " m=" << edges.size());
        CHECK(w == doctest::Approx(expected));
        CHECK(parmcb::is_directed_cycle_basis(g, cycles));
        CHECK(cycles_weight(g, cycles) == doctest::Approx(w));
    }
}

TEST_CASE("directed binary search, multiple edges, antiparallel edges and loops against the oracle") {
    std::mt19937 rng(52);
    for (int iteration = 0; iteration < 150; iteration++) {
        const std::size_t n = 1 + rng() % 6;
        auto edges = oracle::random_edges(rng, n, n + rng() % 10, false, 6);
        const double expected = oracle::minimum_cycle_basis_weight(n, edges);
        DiGraph g = build<DiGraph>(n, edges);
        std::vector<DiCycle> cycles;
        const double w = parmcb::mcb_sva_directed_iso_binary_search(g, get(edge_weight, g), std::back_inserter(cycles),
                1e-9, rng());
        INFO("iteration " << iteration << " n=" << n << " m=" << edges.size());
        CHECK(w == doctest::Approx(expected));
        CHECK(parmcb::is_directed_cycle_basis(g, cycles));
        CHECK(cycles_weight(g, cycles) == doctest::Approx(w));
    }
}

TEST_CASE("directed binary search, bidirectional graphs") {
    std::mt19937 rng(53);
    for (int iteration = 0; iteration < 50; iteration++) {
        const std::size_t n = 2 + rng() % 6;
        auto edges = oracle::random_edges(rng, n, n + rng() % 10, false, 6);
        const double expected = oracle::minimum_cycle_basis_weight(n, edges);
        BiGraph g = build<BiGraph>(n, edges);
        std::vector<std::list<std::pair<graph_traits<BiGraph>::edge_descriptor, int>>> cycles;
        const double w = parmcb::mcb_sva_directed_iso_binary_search(g, get(edge_weight, g), std::back_inserter(cycles),
                1e-9, rng());
        INFO("iteration " << iteration << " n=" << n << " m=" << edges.size());
        CHECK(w == doctest::Approx(expected));
        CHECK(parmcb::is_directed_cycle_basis(g, cycles));
    }
}

TEST_CASE("directed binary search, the same weight as the other directed algorithm on larger graphs") {
    std::mt19937 rng(54);
    for (int iteration = 0; iteration < 12; iteration++) {
        const std::size_t n = 15 + rng() % 25;
        auto edges = oracle::random_edges(rng, n, n + rng() % 50, false, 9);
        DiGraph g = build<DiGraph>(n, edges);
        auto weight = get(edge_weight, g);
        std::vector<DiCycle> a, b;
        const double bs = parmcb::mcb_sva_directed_iso_binary_search(g, weight, std::back_inserter(a), 1e-9, rng());
        const double exact = parmcb::mcb_sva_directed(g, weight, std::back_inserter(b), 1e-9, rng());
        INFO("iteration " << iteration << " n=" << n << " m=" << edges.size());
        CHECK(bs == doctest::Approx(exact));
        CHECK(parmcb::is_directed_cycle_basis(g, a));
    }
}

TEST_CASE("directed binary search, the size of the blocks does not change the weight") {
    std::mt19937 rng(55);
    for (int iteration = 0; iteration < 8; iteration++) {
        const std::size_t n = 15 + rng() % 15;
        auto edges = oracle::random_edges(rng, n, n + rng() % 40, false, 7);
        DiGraph g = build<DiGraph>(n, edges);
        auto weight = get(edge_weight, g);
        std::vector<DiCycle> exact_cycles;
        const double expected = parmcb::mcb_sva_directed(g, weight, std::back_inserter(exact_cycles), 1e-9, rng());
        for (std::size_t block : { 1, 2, 5, 16, 100000 }) {
            std::vector<DiCycle> cycles;
            const double w = parmcb::mcb_sva_directed_iso_binary_search(g, weight, std::back_inserter(cycles), 1e-9,
                    rng(), block);
            INFO("iteration " << iteration << " block " << block);
            CHECK(w == doctest::Approx(expected));
            CHECK(parmcb::is_directed_cycle_basis(g, cycles));
        }
    }
}

TEST_CASE("directed binary search, a loop, parallel and antiparallel edges") {
    DiGraph g(3);
    add_edge(0, 0, 4.0, g);
    add_edge(0, 1, 1.0, g);
    add_edge(0, 1, 2.0, g);
    add_edge(1, 0, 3.0, g);
    add_edge(1, 2, 1.0, g);
    std::vector<DiCycle> cycles;
    const double w = parmcb::mcb_sva_directed_iso_binary_search(g, get(edge_weight, g), std::back_inserter(cycles),
            1e-6, 3);
    // loop (4) + {0->1 (1), 0->1 (2)} (3) + {0->1 (1), 1->0 (3)} (4)
    CHECK(w == doctest::Approx(11.0));
    CHECK(cycles.size() == 3);
    CHECK(parmcb::is_directed_cycle_basis(g, cycles));
}

TEST_CASE("directed binary search, the same seed gives the same cycles") {
    std::mt19937 rng(56);
    for (int iteration = 0; iteration < 6; iteration++) {
        const std::size_t n = 12 + rng() % 12;
        auto edges = oracle::random_edges(rng, n, n + rng() % 25, false, 5);
        DiGraph g = build<DiGraph>(n, edges);
        auto weight = get(edge_weight, g);
        const std::uint64_t seed = rng();
        std::vector<DiCycle> a, b;
        parmcb::mcb_sva_directed_iso_binary_search(g, weight, std::back_inserter(a), 1e-3, seed);
        parmcb::mcb_sva_directed_iso_binary_search(g, weight, std::back_inserter(b), 1e-3, seed);
        CHECK(a == b);
    }
}

#ifdef PARMCB_HAVE_TBB
TEST_CASE("directed binary search, the parallel version gives the same cycles") {
    std::mt19937 rng(57);
    for (int iteration = 0; iteration < 6; iteration++) {
        const std::size_t n = 12 + rng() % 20;
        auto edges = oracle::random_edges(rng, n, n + rng() % 40, false, 5);
        DiGraph g = build<DiGraph>(n, edges);
        auto weight = get(edge_weight, g);
        const std::uint64_t seed = rng();
        std::vector<DiCycle> a, b;
        const double wa = parmcb::mcb_sva_directed_iso_binary_search(g, weight, std::back_inserter(a), 1e-3, seed);
        const double wb = parmcb::mcb_sva_directed_iso_binary_search_tbb(g, weight, std::back_inserter(b), 1e-3, seed);
        INFO("iteration " << iteration << " n=" << n << " m=" << edges.size());
        CHECK(wa == wb);
        CHECK(a == b);
    }
}
#endif

/*
 * A basis found modulo a prime is a basis, and it is not lighter than the minimum. The primes are large, hence a
 * single combination per node and a single run are also right almost always, and the tests of the tree above
 * check what happens when a decision is wrong.
 */
TEST_CASE("directed binary search, a single combination and a single run give a basis which is not lighter than the minimum") {
    std::mt19937 rng(58);
    for (int iteration = 0; iteration < 40; iteration++) {
        const std::size_t n = 12 + rng() % 20;
        auto edges = oracle::random_edges(rng, n, n + rng() % 40, false, 9);
        DiGraph g = build<DiGraph>(n, edges);
        auto weight = get(edge_weight, g);
        std::vector<DiCycle> exact_cycles;
        const double expected = parmcb::mcb_sva_directed(g, weight, std::back_inserter(exact_cycles), 1e-9, rng());
        std::vector<DiCycle> cycles;
        const double w = parmcb::mcb_sva_directed_iso_binary_search(g, weight, std::back_inserter(cycles), 0.9, rng(), 2,
                1);
        INFO("iteration " << iteration << " n=" << n << " m=" << edges.size());
        CHECK(w >= expected - 1e-9);
        CHECK(parmcb::is_directed_cycle_basis(g, cycles));
        CHECK(cycles_weight(g, cycles) == doctest::Approx(w));
    }
}

TEST_CASE("directed binary search, trees, empty graphs and wrong arguments") {
    DiGraph tree(4);
    add_edge(0, 1, 1.0, tree);
    add_edge(1, 2, 1.0, tree);
    add_edge(3, 2, 1.0, tree);
    std::vector<DiCycle> cycles;
    CHECK(parmcb::mcb_sva_directed_iso_binary_search(tree, get(edge_weight, tree), std::back_inserter(cycles)) == 0.0);
    CHECK(cycles.empty());

    DiGraph empty;
    CHECK(parmcb::mcb_sva_directed_iso_binary_search(empty, get(edge_weight, empty), std::back_inserter(cycles)) == 0.0);

    DiGraph g(3);
    add_edge(0, 1, 1.0, g);
    add_edge(1, 2, 1.0, g);
    add_edge(2, 0, 1.0, g);
    CHECK_THROWS_AS(parmcb::mcb_sva_directed_iso_binary_search(g, get(edge_weight, g), std::back_inserter(cycles), 0.0),
            std::invalid_argument);
    CHECK_THROWS_AS(parmcb::mcb_sva_directed_iso_binary_search(g, get(edge_weight, g), std::back_inserter(cycles), 1.0),
            std::invalid_argument);

    DiGraph zero(3);
    add_edge(0, 1, 1.0, zero);
    add_edge(1, 2, 1.0, zero);
    add_edge(2, 0, 0.0, zero);
    CHECK_THROWS(parmcb::mcb_sva_directed_iso_binary_search(zero, get(edge_weight, zero), std::back_inserter(cycles)));
}

/*
 * The tree alone, like the one of GF(2): never returns a cycle which is orthogonal to the vector, never one which
 * is before the first non-orthogonal cycle, and with enough combinations finds exactly the first one.
 */
TEST_CASE("the combination tree modulo a prime finds the first non-orthogonal cycle") {
    std::mt19937 rng(59);
    const std::size_t dimension = 150;
    const std::uint32_t p = 10007;
    std::vector<parmcb::detail::CombinationTreeFp::Cycle> cycles(250);
    for (auto &c : cycles) {
        std::set<std::uint32_t> s;
        const std::size_t len = 2 + rng() % 8;
        while (s.size() < len)
            s.insert(rng() % dimension);
        for (std::uint32_t coordinate : s)
            c.emplace_back(coordinate, rng() % 2 ? 1 : -1);
    }
    for (std::size_t k : { 1, 3 }) {
        parmcb::detail::CombinationTreeFp tree(cycles, dimension, p, k, 4, 77);
        std::size_t exact = 0, total = 0;
        for (int iteration = 0; iteration < 400; iteration++) {
            // a vector which is non-zero in a few coordinates only, to have a long prefix of orthogonal cycles
            std::vector<std::uint32_t> s(dimension, 0);
            const std::size_t ones = 1 + rng() % 3;
            for (std::size_t i = 0; i < ones; i++)
                s[rng() % dimension] = 1 + rng() % (p - 1);
            const std::size_t expected = tree.find_linear(s);
            std::size_t decisions = 0;
            const std::size_t found = tree.find(s, decisions);
            total++;
            if (found == expected) {
                exact++;
            } else if (found != parmcb::detail::CombinationTreeFp::NOT_FOUND) {
                CHECK(tree.product(found, s) != 0);
                CHECK(found > expected);
            }
        }
        INFO("k = " << k);
        // the probability of a wrong decision is about 1/p per combination, so wrong decisions are very rare
        CHECK(exact >= total - 3);
    }
}

#ifdef PARMCB_PROFILING
TEST_CASE("directed binary search, the profile has its phase and counters") {
    std::mt19937 rng(60);
    auto edges = oracle::random_edges(rng, 20, 45, false, 7);
    DiGraph g = build<DiGraph>(20, edges);
    auto &r = parmcb::profile::Recorder::instance();
    parmcb::profile::reset();
    std::vector<DiCycle> cycles;
    parmcb::mcb_sva_directed_iso_binary_search(g, get(edge_weight, g), std::back_inserter(cycles), 0.1, 1);
    CHECK(r.counter(parmcb::profile::COUNTER_BS_DECISIONS) > 0);
    CHECK(r.calls(parmcb::profile::PHASE_COMBINATIONS) >= 1);
    CHECK(r.counter(parmcb::profile::COUNTER_ITERATIONS) >= cycles.size());
}
#endif
