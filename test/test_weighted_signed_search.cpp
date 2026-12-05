//    Copyright (C) Dimitrios Michail 2019 - 2026.
// Distributed under the Boost Software License, Version 1.0.
//    (See accompanying file LICENSE_1_0.txt or copy at
//          https://www.boost.org/LICENSE_1_0.txt)

#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"

#include <random>
#include <set>
#include <vector>

#include <boost/graph/adjacency_list.hpp>

#include <parmcb/detail/signed_dijkstra.hpp>
#include <parmcb/detail/weighted_signed_search.hpp>
#include <parmcb/parmcb_sva_signed.hpp>
#include <parmcb/parmcb_sva_signed_tbb.hpp>
#include <parmcb/verify.hpp>

#include "directed_oracle.hpp"

/*
 * The search with reusable memory must give the same results as the search of bidirectional_signed_dijkstra(), which
 * allocates all its memory on every call: the same cycle, the same weight, and the same decision on whether a cycle
 * exists. The old function is the reference.
 */

using namespace boost;

template<class Weight>
struct Fixture {
    typedef adjacency_list<vecS, vecS, undirectedS, no_property, property<edge_weight_t, Weight>> Graph;
    typedef typename graph_traits<Graph>::edge_descriptor Edge;
    typedef typename graph_traits<Graph>::vertex_descriptor Vertex;

    static Graph random_graph(std::mt19937 &rng, std::size_t n, std::size_t m, int max_weight, bool loops_and_multi) {
        Graph g(n);
        std::set<std::pair<std::size_t, std::size_t>> used;
        for (std::size_t i = 0; i < m; i++) {
            std::size_t a = rng() % n, b = rng() % n;
            if (!loops_and_multi) {
                if (a == b || used.count({ std::min(a, b), std::max(a, b) }))
                    continue;
                used.insert({ std::min(a, b), std::max(a, b) });
            }
            add_edge(a, b, static_cast<Weight>(1 + rng() % max_weight), g);
        }
        return g;
    }

    // random subset of the edges, each one with the given probability in percent
    static std::set<Edge> random_edges(std::mt19937 &rng, const Graph &g, unsigned percent) {
        std::set<Edge> result;
        typename graph_traits<Graph>::edge_iterator ei, ee;
        for (boost::tie(ei, ee) = edges(g); ei != ee; ++ei)
            if (rng() % 100 < percent)
                result.insert(*ei);
        return result;
    }
};

template<class Weight>
static void compare_searches(unsigned seed, int iterations, bool loops_and_multi, int max_weight) {
    typedef Fixture<Weight> F;
    typedef typename F::Graph Graph;
    typedef typename F::Edge Edge;

    std::mt19937 rng(seed);
    for (int it = 0; it < iterations; it++) {
        const std::size_t n = 2 + rng() % 12;
        Graph g = F::random_graph(rng, n, n + rng() % (3 * n), max_weight, loops_and_multi);
        auto weight = get(edge_weight, g);

        parmcb::detail::WeightedSignedGraph<Graph, decltype(weight)> fast(g, weight);
        parmcb::detail::WeightedSignedWorkspace<Graph, Weight> ws(fast);

        // many searches with the same memory, with different supports, to check the reset
        for (int round = 0; round < 6; round++) {
            std::set<Edge> signed_edges = F::random_edges(rng, g, 10 + rng() % 70);
            std::set<Edge> hidden = F::random_edges(rng, g, rng() % 40);
            const bool use_hidden = rng() % 2;
            const auto signed_flags = fast.make_flags(signed_edges);
            const auto hidden_flags = fast.make_flags(hidden);

            for (int q = 0; q < 6; q++) {
                const std::size_t s = rng() % n;
                std::size_t t = rng() % n;
                const bool s_pos = rng() % 2;
                bool t_pos = rng() % 2;
                if (s == t && s_pos == t_pos)
                    t_pos = !t_pos;
                const bool use_limit = rng() % 2;
                const Weight limit = static_cast<Weight>(1 + rng() % (5 * max_weight));

                auto expected = parmcb::bidirectional_signed_dijkstra(g, weight, signed_edges, hidden, use_hidden, s,
                        s_pos, t, t_pos, use_limit, limit);
                auto actual = fast.find(ws, s, s_pos, t, t_pos, signed_flags, use_hidden ? &hidden_flags : nullptr,
                        use_limit, limit);

                INFO("seed " << seed << " iteration " << it << " round " << round << " query " << q);
                REQUIRE(std::get<2>(actual) == std::get<2>(expected));
                if (std::get<2>(expected)) {
                    CHECK(std::get<1>(actual) == std::get<1>(expected));
                    CHECK(std::get<0>(actual) == std::get<0>(expected));
                }
            }
        }
    }
}

TEST_CASE("same results as the reference search, simple graphs with integer weights") {
    compare_searches<int>(1, 400, false, 9);
}

TEST_CASE("same results as the reference search, multiple edges and self-loops") {
    compare_searches<int>(2, 400, true, 9);
}

TEST_CASE("same results as the reference search, double weights") {
    compare_searches<double>(3, 400, true, 50);
}

TEST_CASE("same results as the reference search, many ties, small weights") {
    compare_searches<int>(4, 600, true, 2);
}

TEST_CASE("same results as the reference search, larger graphs") {
    typedef Fixture<double> F;
    std::mt19937 rng(5);
    for (int it = 0; it < 6; it++) {
        const std::size_t n = 200 + rng() % 300;
        F::Graph g = F::random_graph(rng, n, 3 * n, 30, false);
        auto weight = get(edge_weight, g);
        parmcb::detail::WeightedSignedGraph<F::Graph, decltype(weight)> fast(g, weight);
        parmcb::detail::WeightedSignedWorkspace<F::Graph, double> ws(fast);
        for (int round = 0; round < 4; round++) {
            auto signed_edges = F::random_edges(rng, g, 3 + rng() % 30);
            const auto flags = fast.make_flags(signed_edges);
            for (int q = 0; q < 30; q++) {
                const std::size_t s = rng() % n;
                auto expected = parmcb::bidirectional_signed_dijkstra(g, weight, signed_edges, std::set<F::Edge> { },
                        false, s, true, s, false, false, 0.0);
                auto actual = fast.find(ws, s, true, s, false, flags, nullptr, false, 0.0);
                REQUIRE(std::get<2>(actual) == std::get<2>(expected));
                if (std::get<2>(expected)) {
                    CHECK(std::get<1>(actual) == std::get<1>(expected));
                    CHECK(std::get<0>(actual) == std::get<0>(expected));
                }
            }
        }
    }
}

/*
 * The drivers which use the search: minimum cycle bases of random weighted graphs, compared with a brute force
 * enumeration, with many ties, and the parallel version compared with the sequential one.
 */
template<class Weight>
static void check_drivers(unsigned seed, int iterations, int max_weight) {
    typedef Fixture<Weight> F;
    typedef typename F::Graph Graph;
    typedef typename F::Edge Edge;
    typedef std::list<Edge> Cycle;

    std::mt19937 rng(seed);
    for (int it = 0; it < iterations; it++) {
        const std::size_t n = 3 + rng() % 7;
        auto specs = oracle::random_edges(rng, n, n + 1 + rng() % 10, true, max_weight);
        Graph g(n);
        for (const auto &e : specs)
            add_edge(e.s, e.t, static_cast<Weight>(e.w), g);
        auto weight = get(edge_weight, g);
        const double expected = oracle::minimum_cycle_basis_weight_gf2(n, specs);

        std::vector<Cycle> sequential, parallel;
        const Weight ws = parmcb::mcb_sva_signed(g, weight, std::back_inserter(sequential));
        const Weight wp = parmcb::mcb_sva_signed_tbb(g, weight, std::back_inserter(parallel));
        INFO("seed " << seed << " iteration " << it << " n=" << n << " m=" << specs.size());
        CHECK(static_cast<double>(ws) == doctest::Approx(expected));
        CHECK(static_cast<double>(wp) == doctest::Approx(expected));
        CHECK(sequential.size() == parallel.size());
        CHECK(parmcb::is_undirected_cycle_basis(g, sequential));
        CHECK(parmcb::is_undirected_cycle_basis(g, parallel));
    }
}

TEST_CASE("drivers give a minimum cycle basis, integer weights with many ties") {
    check_drivers<int>(21, 200, 2);
}

TEST_CASE("drivers give a minimum cycle basis, double weights") {
    check_drivers<double>(22, 200, 40);
}

TEST_CASE("parallel driver has the weight of the sequential one, larger graphs") {
    typedef Fixture<double> F;
    std::mt19937 rng(23);
    for (int it = 0; it < 12; it++) {
        const std::size_t n = 30 + rng() % 90;
        F::Graph g = F::random_graph(rng, n, 2 * n + rng() % (2 * n), 6, false);
        auto weight = get(edge_weight, g);
        std::vector<std::list<F::Edge>> sequential, parallel;
        const double ws = parmcb::mcb_sva_signed(g, weight, std::back_inserter(sequential));
        const double wp = parmcb::mcb_sva_signed_tbb(g, weight, std::back_inserter(parallel));
        CHECK(ws == doctest::Approx(wp));
        CHECK(sequential.size() == parallel.size());
        CHECK(parmcb::is_undirected_cycle_basis(g, parallel));
    }
}
