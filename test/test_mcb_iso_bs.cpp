//    Copyright (C) Dimitrios Michail 2019 - 2026.
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE_1_0.txt or copy at
// http://www.boost.org/LICENSE_1_0.txt)

#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"

#include <cmath>
#include <functional>
#include <list>
#include <random>
#include <vector>

#include <boost/graph/adjacency_list.hpp>

#include <parmcb/parmcb.hpp>
#include <parmcb/parmcb_sva_iso_bs.hpp>
#include <parmcb/verify.hpp>
#include <parmcb/verify_minimum.hpp>
#include <parmcb/wrappers.hpp>
#include "directed_oracle.hpp"

using namespace boost;
typedef adjacency_list<vecS, vecS, undirectedS, no_property, property<edge_weight_t, double> > Graph;
typedef std::list<graph_traits<Graph>::edge_descriptor> Cycle;

static Graph make_graph(std::size_t n, const std::vector<oracle::EdgeSpec> &edges) {
    Graph g(n);
    for (const auto &e : edges)
        add_edge(e.s, e.t, e.w, g);
    return g;
}

static double total_weight(const Graph &g, const std::vector<Cycle> &cycles) {
    double sum = 0.0;
    for (const auto &c : cycles)
        for (const auto &e : c)
            sum += get(edge_weight, g, e);
    return sum;
}

/*
 * With the failure probability so small, the algorithm gives a minimum basis on every graph of the tests.
 */
TEST_CASE("the binary search gives the weight of the oracle on small graphs") {
    std::mt19937 rng(31);
    for (int iteration = 0; iteration < 200; iteration++) {
        const std::size_t n = 3 + rng() % 7;
        auto edges = oracle::random_edges(rng, n, n + rng() % 12, true, 6);
        const double expected = oracle::minimum_cycle_basis_weight_gf2(n, edges);
        Graph g = make_graph(n, edges);
        std::vector<Cycle> cycles;
        const double w = parmcb::mcb_sva_iso_binary_search(g, get(edge_weight, g), std::back_inserter(cycles), 1e-9,
                rng());
        INFO("iteration " << iteration << " n=" << n << " m=" << edges.size());
        CHECK(w == doctest::Approx(expected));
        CHECK(parmcb::is_undirected_cycle_basis(g, cycles));
        CHECK(total_weight(g, cycles) == doctest::Approx(w));
    }
}

TEST_CASE("the binary search gives the same weight as the other algorithms on larger graphs") {
    std::mt19937 rng(32);
    for (int iteration = 0; iteration < 25; iteration++) {
        const std::size_t n = 20 + rng() % 40;
        auto edges = oracle::random_edges(rng, n, n + rng() % 80, true, 9);
        Graph g = make_graph(n, edges);
        auto weight = get(edge_weight, g);
        std::vector<Cycle> a, b, c;
        const double bs = parmcb::mcb_sva_iso_binary_search(g, weight, std::back_inserter(a), 1e-9, rng());
        INFO("iteration " << iteration << " n=" << n << " m=" << edges.size());
        CHECK(bs == doctest::Approx(parmcb::mcb_sva_signed(g, weight, std::back_inserter(b))));
        CHECK(bs == doctest::Approx(parmcb::mcb_sva_iso_trees(g, weight, std::back_inserter(c))));
        CHECK(parmcb::is_undirected_cycle_basis(g, a));
    }
}

/*
 * The leaves of the tree are blocks of cycles. The size of the blocks changes the shape of the tree and the
 * random numbers, but not the weight.
 */
TEST_CASE("the size of the blocks does not change the weight") {
    std::mt19937 rng(33);
    for (int iteration = 0; iteration < 10; iteration++) {
        const std::size_t n = 25 + rng() % 25;
        auto edges = oracle::random_edges(rng, n, n + rng() % 70, true, 7);
        Graph g = make_graph(n, edges);
        auto weight = get(edge_weight, g);
        std::vector<Cycle> exact;
        const double expected = parmcb::mcb_sva_iso_trees(g, weight, std::back_inserter(exact));
        for (std::size_t block : { 1, 2, 3, 7, 16, 64, 100000 }) {
            std::vector<Cycle> cycles;
            const double w = parmcb::mcb_sva_iso_binary_search(g, weight, std::back_inserter(cycles), 1e-9, rng(),
                    block);
            INFO("iteration " << iteration << " block " << block << " n=" << n << " m=" << edges.size());
            CHECK(w == doctest::Approx(expected));
            CHECK(parmcb::is_undirected_cycle_basis(g, cycles));
        }
    }
}

/*
 * The checker accepts the result, which is how the Monte Carlo algorithm becomes a Las Vegas one.
 */
TEST_CASE("the certificate of the binary search is accepted by the checker") {
    std::mt19937 rng(34);
    for (int iteration = 0; iteration < 40; iteration++) {
        const std::size_t n = 8 + rng() % 40;
        auto edges = oracle::random_edges(rng, n, n + rng() % 70, true, 8);
        Graph g = make_graph(n, edges);
        auto weight = get(edge_weight, g);
        std::vector<Cycle> cycles, certificate;
        const double w = parmcb::mcb_sva_iso_binary_search_certified(g, weight, std::back_inserter(cycles),
                std::back_inserter(certificate), 1e-9, rng());
        INFO("iteration " << iteration << " n=" << n << " m=" << edges.size());
        CHECK(certificate.size() == cycles.size());
        CHECK(parmcb::is_minimum_cycle_basis(g, weight, cycles, certificate));
        CHECK(total_weight(g, cycles) == doctest::Approx(w));
    }
}

TEST_CASE("the same seed gives the same cycles") {
    std::mt19937 rng(35);
    for (int iteration = 0; iteration < 10; iteration++) {
        const std::size_t n = 20 + rng() % 30;
        auto edges = oracle::random_edges(rng, n, n + rng() % 60, true, 5);
        Graph g = make_graph(n, edges);
        auto weight = get(edge_weight, g);
        const std::uint64_t seed = rng();
        std::vector<Cycle> a, b;
        parmcb::mcb_sva_iso_binary_search(g, weight, std::back_inserter(a), 1e-6, seed);
        parmcb::mcb_sva_iso_binary_search(g, weight, std::back_inserter(b), 1e-6, seed);
        CHECK(a == b);
    }
}

#ifdef PARMCB_HAVE_TBB
TEST_CASE("the parallel version gives the same cycles for the same seed") {
    std::mt19937 rng(36);
    for (int iteration = 0; iteration < 15; iteration++) {
        const std::size_t n = 20 + rng() % 40;
        auto edges = oracle::random_edges(rng, n, n + rng() % 80, true, 4);
        Graph g = make_graph(n, edges);
        auto weight = get(edge_weight, g);
        const std::uint64_t seed = rng();
        std::vector<Cycle> a, b;
        const double wa = parmcb::mcb_sva_iso_binary_search(g, weight, std::back_inserter(a), 1e-6, seed);
        const double wb = parmcb::mcb_sva_iso_binary_search_tbb(g, weight, std::back_inserter(b), 1e-6, seed);
        INFO("iteration " << iteration << " n=" << n << " m=" << edges.size());
        CHECK(wa == wb);
        CHECK(a == b);
    }
}
#endif

TEST_CASE("the binary search works with multiple edges and loops, with the wrapper") {
    std::mt19937 rng(37);
    typedef std::back_insert_iterator<std::vector<Cycle>> Out;
    typedef decltype(get(edge_weight, std::declval<Graph &>())) Weight;
    for (int iteration = 0; iteration < 100; iteration++) {
        const std::size_t n = 1 + rng() % 7;
        auto edges = oracle::random_edges(rng, n, n + rng() % 12, false, 6);
        const double expected = oracle::minimum_cycle_basis_weight_gf2(n, edges);
        Graph g = make_graph(n, edges);
        auto weight = get(edge_weight, g);
        INFO("iteration " << iteration << " n=" << n << " m=" << edges.size());
        std::vector<Cycle> cycles;
        const std::uint64_t seed = rng();
        std::function<double(const Graph &, const Weight &, Out)> algo = [seed](const Graph &gg, const Weight &ww,
                Out o) {
            return parmcb::mcb_sva_iso_binary_search(gg, ww, o, 1e-9, seed);
        };
        auto wrapped = parmcb::add_multiple_edges_and_self_loops_support<Graph, Weight, Out>(algo);
        const double w = wrapped(g, weight, std::back_inserter(cycles));
        CHECK(w == doctest::Approx(expected));
        CHECK(parmcb::is_undirected_cycle_basis(g, cycles));
    }
}

TEST_CASE("graphs without cycles and with one cycle") {
    Graph tree(4);
    add_edge(0, 1, 1.0, tree);
    add_edge(1, 2, 2.0, tree);
    add_edge(2, 3, 3.0, tree);
    std::vector<Cycle> cycles;
    CHECK(parmcb::mcb_sva_iso_binary_search(tree, get(edge_weight, tree), std::back_inserter(cycles)) == 0.0);
    CHECK(cycles.empty());

    Graph ring(5);
    for (int i = 0; i < 5; i++)
        add_edge(i, (i + 1) % 5, 1.0 + i, ring);
    CHECK(parmcb::mcb_sva_iso_binary_search(ring, get(edge_weight, ring), std::back_inserter(cycles)) == 15.0);
    CHECK(cycles.size() == 1);

    Graph empty;
    CHECK(parmcb::mcb_sva_iso_binary_search(empty, get(edge_weight, empty), std::back_inserter(cycles)) == 0.0);
}

/*
 * With a single combination per node the searches go wrong often. The result is a cycle basis anyway, as the
 * cycle which is found is always non-orthogonal to the support vector, and it is never lighter than the optimum.
 * When a search finds nothing in its last block, a linear scan finds the cycle.
 */
TEST_CASE("few combinations give a cycle basis which is not lighter than the minimum") {
    std::mt19937 rng(40);
    std::size_t heavier = 0;
    for (int iteration = 0; iteration < 40; iteration++) {
        const std::size_t n = 25 + rng() % 40;
        auto edges = oracle::random_edges(rng, n, n + rng() % 80, true, 9);
        Graph g = make_graph(n, edges);
        auto weight = get(edge_weight, g);
        std::vector<Cycle> exact;
        const double expected = parmcb::mcb_sva_iso_trees(g, weight, std::back_inserter(exact));
        std::vector<Cycle> cycles;
        const double w = parmcb::mcb_sva_iso_binary_search(g, weight, std::back_inserter(cycles), 0.5, rng(), 2, 1);
        INFO("iteration " << iteration << " n=" << n << " m=" << edges.size());
        CHECK(w >= expected - 1e-9);
        CHECK(parmcb::is_undirected_cycle_basis(g, cycles));
        CHECK(total_weight(g, cycles) == doctest::Approx(w));
        if (w > expected + 1e-9)
            heavier++;
    }
    // the checks above would be pointless if the algorithm never went wrong
    CHECK(heavier > 0);
}

TEST_CASE("the error probability must be in (0,1)") {
    Graph g(3);
    add_edge(0, 1, 1.0, g);
    add_edge(1, 2, 1.0, g);
    add_edge(2, 0, 1.0, g);
    std::vector<Cycle> cycles;
    CHECK_THROWS_AS(parmcb::mcb_sva_iso_binary_search(g, get(edge_weight, g), std::back_inserter(cycles), 0.0),
            std::invalid_argument);
    CHECK_THROWS_AS(parmcb::mcb_sva_iso_binary_search(g, get(edge_weight, g), std::back_inserter(cycles), 1.0),
            std::invalid_argument);
}

/*
 * The tree alone, on random cycles and vectors. A combination of cycles which are orthogonal to a vector is
 * orthogonal, so the search never returns a cycle which is orthogonal, and never returns one which is before
 * the first non-orthogonal cycle. With many combinations it finds exactly the first one. With one combination
 * per node, it often goes wrong.
 */
TEST_CASE("the combination tree finds the first non-orthogonal cycle") {
    std::mt19937 rng(38);
    const std::size_t dimension = 200;
    std::vector<std::vector<std::uint32_t>> cycles(300);
    for (auto &c : cycles) {
        std::set<std::uint32_t> s;
        const std::size_t len = 2 + rng() % 8;
        while (s.size() < len)
            s.insert(rng() % dimension);
        c.assign(s.begin(), s.end());
    }
    const std::size_t words = (dimension + 63) / 64;

    for (std::size_t k : { 1, 40 }) {
        parmcb::detail::CombinationTree tree(cycles, dimension, k, 4, 99);
        std::size_t exact = 0, total = 0;
        for (int iteration = 0; iteration < 400; iteration++) {
            std::vector<std::uint64_t> s(words, 0);
            // sparse vectors orthogonal to most of the cycles
            const std::size_t ones = 1 + rng() % 3;
            for (std::size_t i = 0; i < ones; i++) {
                const std::uint32_t c = rng() % dimension;
                s[c >> 6] ^= std::uint64_t(1) << (c & 63);
            }
            const std::size_t expected = tree.find_linear(s);
            std::size_t decisions = 0;
            const std::size_t found = tree.find(s, decisions);
            total++;
            if (found == expected) {
                exact++;
            } else if (found != parmcb::detail::CombinationTree::NOT_FOUND) {
                CHECK(tree.is_odd(found, s));
                CHECK(found > expected);
            }
        }
        INFO("k = " << k);
        if (k == 40) {
            CHECK(exact == total);
        } else {
            // a single combination goes wrong often, which shows that the case above can fail
            CHECK(exact > 0);
            CHECK(exact < total);
        }
    }
}

#ifdef PARMCB_PROFILING
TEST_CASE("the profile of the binary search has its phase and counters") {
    std::mt19937 rng(39);
    auto edges = oracle::random_edges(rng, 40, 90, true, 7);
    Graph g = make_graph(40, edges);
    auto &r = parmcb::profile::Recorder::instance();
    parmcb::profile::reset();
    std::vector<Cycle> cycles;
    parmcb::mcb_sva_iso_binary_search(g, get(edge_weight, g), std::back_inserter(cycles), 1e-9, 1);
    CHECK(r.counter(parmcb::profile::COUNTER_ITERATIONS) == cycles.size());
    CHECK(r.counter(parmcb::profile::COUNTER_BS_DECISIONS) > 0);
    CHECK(r.counter(parmcb::profile::COUNTER_BS_FALLBACKS) == 0);
    CHECK(r.calls(parmcb::profile::PHASE_COMBINATIONS) == 1);

    // a single combination per node makes wrong decisions, which are counted
    parmcb::profile::reset();
    cycles.clear();
    for (std::uint64_t seed = 1; seed <= 5; seed++)
        parmcb::mcb_sva_iso_binary_search(g, get(edge_weight, g), std::back_inserter(cycles), 0.5, seed, 2, 1);
    CHECK(r.counter(parmcb::profile::COUNTER_BS_FALLBACKS) > 0);
}
#endif
