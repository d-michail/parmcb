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

#include <parmcb/parmcb.hpp>
#include <parmcb/parmcb_approx_sva_iso_bs.hpp>
#include <parmcb/verify.hpp>

#include "directed_oracle.hpp"

/*
 * The approximation algorithms with the binary search over the isometric cycles for the spanner, and the order of the
 * cycles of the algorithms with threads, which is the one of the sequential algorithms.
 */

using namespace boost;
typedef adjacency_list<vecS, vecS, undirectedS, no_property, property<edge_weight_t, double> > Graph;
typedef graph_traits<Graph>::edge_descriptor Edge;
typedef std::list<Edge> Cycle;
typedef adjacency_list<vecS, vecS, directedS, no_property, property<edge_weight_t, double> > DiGraph;
typedef std::list<std::pair<graph_traits<DiGraph>::edge_descriptor, int>> DiCycle;

template<class G>
static G make_graph(std::size_t n, const std::vector<oracle::EdgeSpec> &edges) {
    G g(n);
    for (const auto &e : edges)
        add_edge(e.s, e.t, e.w, g);
    return g;
}

static std::vector<std::set<Edge>> edge_sets(const std::vector<Cycle> &cycles) {
    std::vector<std::set<Edge>> result;
    for (const auto &c : cycles)
        result.emplace_back(c.begin(), c.end());
    return result;
}

static double undirected_weight(const Graph &g, const std::vector<Cycle> &cycles) {
    double total = 0.0;
    for (const auto &c : cycles)
        for (const auto &e : c)
            total += get(edge_weight, g, e);
    return total;
}

TEST_CASE("undirected approximation with the binary search: bounds, basis and the exact result for k = 1") {
    std::mt19937 rng(81);
    for (int iteration = 0; iteration < 120; iteration++) {
        const std::size_t n = 3 + rng() % 7;
        // graphs with loops and multiple edges as well
        auto edges = oracle::random_edges(rng, n, n + rng() % 10, iteration % 2 == 0, 1 + rng() % 5);
        const double minimum = oracle::minimum_cycle_basis_weight_gf2(n, edges);
        Graph g = make_graph<Graph>(n, edges);
        auto weight = get(edge_weight, g);
        std::vector<std::size_t> component(n);
        const std::size_t dimension = num_edges(g) - n + connected_components(g, &component[0]);
        for (std::size_t k = 1; k <= 3; k++) {
            std::vector<Cycle> cycles;
            const double w = parmcb::approx_mcb_sva_iso_binary_search(g, weight, k, std::back_inserter(cycles), 1e-9, iteration);
            CHECK(cycles.size() == dimension);
            CHECK(parmcb::is_undirected_cycle_basis(g, cycles));
            CHECK(w == doctest::Approx(undirected_weight(g, cycles)));
            CHECK(w >= minimum - 1e-9);
            CHECK(w <= (2.0 * k - 1.0) * minimum + 1e-9);
            if (k == 1)
                CHECK(w == doctest::Approx(minimum));
        }
    }
}

TEST_CASE("undirected approximation with the binary search: threads give the same cycles in the same order") {
    std::mt19937 rng(82);
    for (int iteration = 0; iteration < 30; iteration++) {
        const std::size_t n = 20 + rng() % 40;
        auto edges = oracle::random_edges(rng, n, 2 * n + rng() % n, true, 1 + rng() % 9);
        Graph g = make_graph<Graph>(n, edges);
        auto weight = get(edge_weight, g);
        for (std::size_t k = 1; k <= 3; k++) {
            std::vector<Cycle> sequential, threads;
            const double ws = parmcb::approx_mcb_sva_iso_binary_search(g, weight, k, std::back_inserter(sequential), 1e-6, 9);
            const double wt = parmcb::approx_mcb_sva_iso_binary_search_tbb(g, weight, k, std::back_inserter(threads), 1e-6, 9);
            CHECK(ws == wt);
            CHECK(edge_sets(sequential) == edge_sets(threads));
        }
    }
}

/*
 * The cycles of the edges which are not in the spanner are put in the order of the edges by the parallel algorithms,
 * and the weight is added in the same order. It used to depend on the threads.
 */
TEST_CASE("approximation with threads: the cycles of the edges outside the spanner are in the order of the sequential algorithm") {
    std::mt19937 rng(83);
    for (int iteration = 0; iteration < 25; iteration++) {
        const std::size_t n = 30 + rng() % 50;
        auto edges = oracle::random_edges(rng, n, 4 * n, true, 1 + rng() % 30);
        Graph g = make_graph<Graph>(n, edges);
        auto weight = get(edge_weight, g);
        for (std::size_t k = 2; k <= 4; k++) {
            std::vector<Cycle> sequential, threads;
            const double ws = parmcb::approx_mcb_sva_fvs_trees(g, weight, k, std::back_inserter(sequential));
            const double wt = parmcb::approx_mcb_sva_fvs_trees_tbb(g, weight, k, std::back_inserter(threads));
            // the same cycles in the same order, and the very same sum of the weights
            CHECK(edge_sets(sequential) == edge_sets(threads));
            CHECK(ws == wt);
        }
    }
}

TEST_CASE("directed approximation with the binary search: bounds, basis, threads and the exact result for k = 1") {
    std::mt19937 rng(84);
    for (int iteration = 0; iteration < 100; iteration++) {
        const std::size_t n = 3 + rng() % 6;
        auto edges = oracle::random_edges(rng, n, n + rng() % 10, iteration % 3 == 0, 1 + rng() % 6);
        const double minimum = oracle::minimum_cycle_basis_weight(n, edges);
        DiGraph g = make_graph<DiGraph>(n, edges);
        auto weight = get(edge_weight, g);
        for (std::size_t k = 1; k <= 3; k++) {
            std::vector<DiCycle> cycles, threads;
            const double w = parmcb::approx_mcb_sva_directed_iso_binary_search(g, weight, k, std::back_inserter(cycles), 1e-9, iteration);
            const double wt = parmcb::approx_mcb_sva_directed_iso_binary_search_tbb(g, weight, k, std::back_inserter(threads), 1e-9, iteration);
            CHECK(parmcb::is_directed_cycle_basis(g, cycles));
            CHECK(w >= minimum - 1e-9);
            CHECK(w <= (2.0 * k - 1.0) * minimum + 1e-9);
            if (k == 1)
                CHECK(w == doctest::Approx(minimum));
            CHECK(w == wt);
            CHECK(cycles == threads);
        }
    }
}

TEST_CASE("approximation with the binary search rejects invalid parameters, also if the spanner has no cycles") {
    // a tree: the spanner has no cycle and the exact algorithm is never needed
    std::vector<oracle::EdgeSpec> path = { { 0, 1, 1.0 }, { 1, 2, 1.0 }, { 2, 3, 1.0 } };
    Graph g = make_graph<Graph>(4, path);
    DiGraph dg = make_graph<DiGraph>(4, path);
    std::vector<Cycle> cycles;
    std::vector<DiCycle> dicycles;
    for (double error : { 0.0, 1.0, -0.5, 2.0 }) {
        CHECK_THROWS_AS(parmcb::approx_mcb_sva_iso_binary_search(g, get(edge_weight, g), 2, std::back_inserter(cycles), error), std::invalid_argument);
        CHECK_THROWS_AS(parmcb::approx_mcb_sva_directed_iso_binary_search(dg, get(edge_weight, dg), 2, std::back_inserter(dicycles), error), std::invalid_argument);
    }
    CHECK_THROWS(parmcb::approx_mcb_sva_iso_binary_search(g, get(edge_weight, g), 0, std::back_inserter(cycles)));
    CHECK_THROWS(parmcb::approx_mcb_sva_directed_iso_binary_search(dg, get(edge_weight, dg), 0, std::back_inserter(dicycles)));
    // and a valid call on the tree gives no cycle
    CHECK(parmcb::approx_mcb_sva_iso_binary_search(g, get(edge_weight, g), 2, std::back_inserter(cycles)) == 0.0);
    CHECK(cycles.empty());
}
