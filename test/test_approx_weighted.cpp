//    Copyright (C) Dimitrios Michail 2019 - 2026.
// Distributed under the Boost Software License, Version 1.0.
//    (See accompanying file LICENSE_1_0.txt or copy at
//          https://www.boost.org/LICENSE_1_0.txt)

#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"

#include <cmath>
#include <functional>
#include <iterator>
#include <list>
#include <map>
#include <random>
#include <set>
#include <vector>

#include <boost/graph/adjacency_list.hpp>
#include <boost/property_map/property_map.hpp>

#include <parmcb/parmcb.hpp>
#include <parmcb/parmcb_approx_sva_signed.hpp>
#include <parmcb/parmcb_approx_sva_trees.hpp>
#include <parmcb/parmcb_sva_signed.hpp>
#include <parmcb/verify.hpp>
#include <parmcb/wrappers.hpp>

#include "directed_oracle.hpp"

/*
 * Tests for the weighted algorithms which build a spanner: the approximation algorithms, and the support of multiple
 * edges and self-loops, which is implemented with the same code and a 1-spanner. The weights of the edges must be
 * used by the exact algorithm which runs on the spanner and by the shortest paths of the spanner, and the cycles
 * of the spanner must be output as cycles of the graph.
 */

using namespace boost;
typedef adjacency_list<vecS, vecS, undirectedS, no_property, property<edge_weight_t, double> > Graph;
typedef graph_traits<Graph>::edge_descriptor Edge;
typedef std::list<Edge> Cycle;
typedef std::back_insert_iterator<std::vector<Cycle>> Out;

static Graph make_graph(std::size_t n, const std::vector<oracle::EdgeSpec> &edges) {
    Graph g(n);
    for (const auto &e : edges)
        add_edge(e.s, e.t, e.w, g);
    return g;
}

static double weight_of_cycles(const Graph &g, const std::vector<Cycle> &cycles) {
    double total = 0.0;
    for (const auto &c : cycles)
        for (const auto &e : c)
            total += get(edge_weight, g, e);
    return total;
}

/*
 * Check the properties which any result must have: a basis of the graph itself (and not of another graph, like the
 * spanner), made of simple cycles, and the reported weight is the weight of the cycles.
 */
static void check_result(const Graph &g, const std::vector<Cycle> &cycles, double reported_weight, std::size_t expected_dimension) {
    CHECK(cycles.size() == expected_dimension);
    CHECK(parmcb::is_undirected_cycle_basis(g, cycles));
    for (const auto &c : cycles) {
        std::set<Edge> distinct(c.begin(), c.end());
        CHECK(distinct.size() == c.size());
        CHECK(parmcb::is_cycle(g, c));
    }
    CHECK(reported_weight == doctest::Approx(weight_of_cycles(g, cycles)));
}

static std::size_t dimension_of(const Graph &g) {
    std::vector<std::size_t> component(num_vertices(g));
    return num_edges(g) - num_vertices(g) + connected_components(g, &component[0]);
}

static std::function<double(const Graph&, const property_map<Graph, edge_weight_t>::type&, Out)> exact_algorithm() {
    return [](const Graph &g, const property_map<Graph, edge_weight_t>::type &w, Out out) {
        return parmcb::mcb_sva_signed(g, w, out);
    };
}

TEST_CASE("multiple edges and self-loops, hand computed weighted example") {
    // triangle 0-1-2 with an additional edge parallel to (0,1), and a loop on vertex 2
    Graph g(3);
    add_edge(0, 1, 1.0, g);
    add_edge(1, 2, 1.0, g);
    add_edge(0, 2, 5.0, g);
    add_edge(0, 1, 3.0, g);
    add_edge(2, 2, 7.0, g);
    // dimension 5 - 3 + 1 = 3. The minimum basis is the cycle of the two parallel edges (1+3), the loop (7) and
    // the triangle (1+1+5), which is lighter than the triangle through the heavier parallel edge (3+1+5).
    auto weight = get(edge_weight, g);
    auto wrapped = parmcb::add_multiple_edges_and_self_loops_support<Graph, decltype(weight), Out>(
            [&](const Graph &gg, const decltype(weight) &w, Out out) {
                return parmcb::mcb_sva_signed(gg, w, out);
            });
    std::vector<Cycle> cycles;
    const double w = wrapped(g, weight, std::back_inserter(cycles));
    CHECK(w == doctest::Approx(18.0));
    check_result(g, cycles, w, 3);

    std::vector<std::size_t> sizes;
    for (const auto &c : cycles)
        sizes.push_back(c.size());
    std::sort(sizes.begin(), sizes.end());
    CHECK(sizes == std::vector<std::size_t> { 1, 2, 3 });
}

TEST_CASE("approximation with k = 1 of a weighted graph is exact, hand computed example") {
    // square with a diagonal, where the diagonal is heavy: the basis is the two triangles' alternative
    Graph g(4);
    add_edge(0, 1, 2.0, g);
    add_edge(1, 2, 2.0, g);
    add_edge(2, 3, 2.0, g);
    add_edge(3, 0, 2.0, g);
    add_edge(0, 2, 3.0, g);
    auto weight = get(edge_weight, g);
    // dimension 2: the two triangles of weight 7 each (the square has weight 8, the triangles are 2+2+3)
    std::vector<Cycle> cycles;
    const double w = parmcb::approx_mcb_sva_signed(g, weight, 1, std::back_inserter(cycles));
    CHECK(w == doctest::Approx(14.0));
    check_result(g, cycles, w, 2);
}

TEST_CASE("multiple edges and self-loops support gives a minimum cycle basis, random weighted multigraphs") {
    std::mt19937 rng(101);
    for (int iteration = 0; iteration < 250; iteration++) {
        const std::size_t n = 1 + rng() % 7;
        auto edges = oracle::random_edges(rng, n, n + rng() % 10, false, 6);
        const double expected = oracle::minimum_cycle_basis_weight_gf2(n, edges);
        Graph g = make_graph(n, edges);
        auto weight = get(edge_weight, g);

        auto wrapped = parmcb::add_multiple_edges_and_self_loops_support<Graph, decltype(weight), Out>(exact_algorithm());
        std::vector<Cycle> cycles;
        const double w = wrapped(g, weight, std::back_inserter(cycles));
        INFO("iteration " << iteration << " n=" << n << " m=" << edges.size());
        CHECK(w == doctest::Approx(expected));
        check_result(g, cycles, w, dimension_of(g));
    }
}

TEST_CASE("approximation of weighted graphs is a basis within the approximation bound, for every k") {
    std::mt19937 rng(102);
    for (int iteration = 0; iteration < 250; iteration++) {
        const std::size_t n = 2 + rng() % 7;
        auto edges = oracle::random_edges(rng, n, n + rng() % 10, false, 8);
        const double exact = oracle::minimum_cycle_basis_weight_gf2(n, edges);
        Graph g = make_graph(n, edges);
        auto weight = get(edge_weight, g);
        for (std::size_t k = 1; k <= 4; k++) {
            std::vector<Cycle> cycles;
            const double w = parmcb::approx_mcb_sva_signed(g, weight, k, std::back_inserter(cycles));
            INFO("iteration " << iteration << " k=" << k << " n=" << n << " m=" << edges.size());
            check_result(g, cycles, w, dimension_of(g));
            CHECK(w >= exact - 1e-9);
            CHECK(w <= (2.0 * k - 1.0) * exact + 1e-9);
            if (k == 1)
                CHECK(w == doctest::Approx(exact));
        }
    }
}

TEST_CASE("approximation with the trees collections, on simple weighted graphs") {
    std::mt19937 rng(103);
    for (int iteration = 0; iteration < 80; iteration++) {
        const std::size_t n = 4 + rng() % 6;
        auto edges = oracle::random_edges(rng, n, n + 1 + rng() % 8, true, 8);
        const double exact = oracle::minimum_cycle_basis_weight_gf2(n, edges);
        Graph g = make_graph(n, edges);
        auto weight = get(edge_weight, g);
        for (std::size_t k = 1; k <= 3; k++) {
            std::vector<Cycle> a, b;
            const double wa = parmcb::approx_mcb_sva_fvs_trees(g, weight, k, std::back_inserter(a));
            const double wb = parmcb::approx_mcb_sva_iso_trees(g, weight, k, std::back_inserter(b));
            INFO("iteration " << iteration << " k=" << k);
            check_result(g, a, wa, dimension_of(g));
            check_result(g, b, wb, dimension_of(g));
            for (double w : { wa, wb }) {
                CHECK(w >= exact - 1e-9);
                CHECK(w <= (2.0 * k - 1.0) * exact + 1e-9);
            }
        }
    }
}

TEST_CASE("approximation of larger weighted graphs, compared with the exact algorithm") {
    std::mt19937 rng(104);
    for (int iteration = 0; iteration < 15; iteration++) {
        const std::size_t n = 40 + rng() % 80;
        const std::size_t m = 2 * n + rng() % (3 * n);
        auto edges = oracle::random_edges(rng, n, m, true, 20);
        Graph g = make_graph(n, edges);
        auto weight = get(edge_weight, g);
        std::vector<Cycle> exact_cycles;
        const double exact = parmcb::mcb_sva_signed(g, weight, std::back_inserter(exact_cycles));
        for (std::size_t k = 1; k <= 3; k++) {
            std::vector<Cycle> cycles;
            const double w = parmcb::approx_mcb_sva_signed(g, weight, k, std::back_inserter(cycles));
            INFO("iteration " << iteration << " n=" << n << " m=" << edges.size() << " k=" << k);
            check_result(g, cycles, w, exact_cycles.size());
            CHECK(w >= exact - 1e-9);
            CHECK(w <= (2.0 * k - 1.0) * exact + 1e-9);
            if (k == 1)
                CHECK(w == doctest::Approx(exact));
        }
    }
}

TEST_CASE("the weights of the spanner are the weights of the graph, a graph where all edges outside the tree are heavy") {
    // A cycle of 6 edges with weight 1, and many chords of weight 100. With k = 2 the chords are not in the spanner when
    // the endpoints are near. Their cycles must use the light edges: if the weights of the spanner were
    // wrong, the shortest paths could be anything.
    const std::size_t n = 6;
    Graph g(n);
    for (std::size_t i = 0; i < n; i++)
        add_edge(i, (i + 1) % n, 1.0, g);
    add_edge(0, 2, 100.0, g);
    add_edge(1, 3, 100.0, g);
    add_edge(2, 4, 100.0, g);
    auto weight = get(edge_weight, g);
    std::vector<Cycle> exact_cycles;
    const double exact = parmcb::mcb_sva_signed(g, weight, std::back_inserter(exact_cycles));
    // the hexagon (6) and, for every chord, the triangle made of the chord and two light edges (102)
    CHECK(exact == doctest::Approx(6.0 + 3 * 102.0));
    for (std::size_t k = 1; k <= 3; k++) {
        std::vector<Cycle> cycles;
        const double w = parmcb::approx_mcb_sva_signed(g, weight, k, std::back_inserter(cycles));
        check_result(g, cycles, w, 4);
        CHECK(w >= exact - 1e-9);
        CHECK(w <= (2.0 * k - 1.0) * exact + 1e-9);
        // no cycle can be heavier than a chord, plus the light edges around
        for (const auto &c : cycles) {
            double cw = 0;
            for (const auto &e : c)
                cw += get(edge_weight, g, e);
            CHECK(cw <= 100.0 + 6.0);
        }
    }
}

#ifdef PARMCB_HAVE_TBB
TEST_CASE("parallel versions give the same result as the sequential versions") {
    std::mt19937 rng(105);
    for (int iteration = 0; iteration < 40; iteration++) {
        const std::size_t n = 5 + rng() % 40;
        auto edges = oracle::random_edges(rng, n, n + rng() % (2 * n), true, 9);
        Graph g = make_graph(n, edges);
        auto weight = get(edge_weight, g);
        for (std::size_t k = 1; k <= 3; k++) {
            std::vector<Cycle> s, t;
            const double ws = parmcb::approx_mcb_sva_signed(g, weight, k, std::back_inserter(s));
            const double wt = parmcb::approx_mcb_sva_signed_tbb(g, weight, k, std::back_inserter(t));
            CHECK(ws == doctest::Approx(wt));
            check_result(g, t, wt, dimension_of(g));
        }
    }
}

TEST_CASE("multiple edges and self-loops support, parallel version") {
    std::mt19937 rng(106);
    for (int iteration = 0; iteration < 60; iteration++) {
        const std::size_t n = 1 + rng() % 7;
        auto edges = oracle::random_edges(rng, n, n + rng() % 10, false, 6);
        const double expected = oracle::minimum_cycle_basis_weight_gf2(n, edges);
        Graph g = make_graph(n, edges);
        auto weight = get(edge_weight, g);
        auto wrapped = parmcb::add_multiple_edges_and_self_loops_support_tbb<Graph, decltype(weight), Out>(exact_algorithm());
        std::vector<Cycle> cycles;
        const double w = wrapped(g, weight, std::back_inserter(cycles));
        CHECK(w == doctest::Approx(expected));
        check_result(g, cycles, w, dimension_of(g));
    }
}
#endif
