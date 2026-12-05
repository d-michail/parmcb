//    Copyright (C) Dimitrios Michail 2019 - 2026.
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE_1_0.txt or copy at
// http://www.boost.org/LICENSE_1_0.txt)

#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"

#include <cmath>
#include <list>
#include <random>
#include <vector>

#include <boost/graph/adjacency_list.hpp>

#include <parmcb/parmcb.hpp>
#include <parmcb/verify.hpp>
#include <parmcb/wrappers.hpp>
#include "directed_oracle.hpp"

using namespace boost;
typedef adjacency_list<vecS, vecS, undirectedS, no_property, property<edge_weight_t, double> > Graph;
typedef adjacency_list<listS, vecS, undirectedS, no_property, property<edge_weight_t, double> > ListGraph;
typedef std::list<graph_traits<Graph>::edge_descriptor> Cycle;

template<class G>
static G make_graph(std::size_t n, const std::vector<oracle::EdgeSpec> &edges) {
    G g(n);
    for (const auto &e : edges)
        add_edge(e.s, e.t, e.w, g);
    return g;
}

/*
 * The collection of Horton contains a minimum cycle basis, so the algorithm gives the weight of the oracle.
 */
TEST_CASE("the trees of all the vertices give the minimum weight, on simple graphs") {
    std::mt19937 rng(21);
    for (int iteration = 0; iteration < 150; iteration++) {
        const std::size_t n = 3 + rng() % 7;
        auto edges = oracle::random_edges(rng, n, n + rng() % 12, true, 6);
        const double expected = oracle::minimum_cycle_basis_weight_gf2(n, edges);
        Graph g = make_graph<Graph>(n, edges);
        std::vector<Cycle> cycles;
        const double w = parmcb::mcb_sva_horton_trees(g, get(edge_weight, g), std::back_inserter(cycles));
        INFO("iteration " << iteration << " n=" << n << " m=" << edges.size());
        CHECK(w == doctest::Approx(expected));
        CHECK(parmcb::is_undirected_cycle_basis(g, cycles));
        double sum = 0.0;
        for (const auto &c : cycles)
            for (const auto &e : c)
                sum += get(edge_weight, g, e);
        CHECK(sum == doctest::Approx(w));
    }
}

/*
 * The algorithms do not accept multiple edges and loops directly, as the other ones of the library. The wrapper
 * removes them and adds the cycles back.
 */
TEST_CASE("the trees of all the vertices work with multiple edges and loops, with the wrapper") {
    std::mt19937 rng(22);
    typedef std::back_insert_iterator<std::vector<Cycle>> Out;
    typedef decltype(get(edge_weight, std::declval<Graph &>())) Weight;
    for (int iteration = 0; iteration < 150; iteration++) {
        const std::size_t n = 1 + rng() % 7;
        auto edges = oracle::random_edges(rng, n, n + rng() % 12, false, 6);
        const double expected = oracle::minimum_cycle_basis_weight_gf2(n, edges);
        Graph g = make_graph<Graph>(n, edges);
        auto weight = get(edge_weight, g);
        INFO("iteration " << iteration << " n=" << n << " m=" << edges.size());

        std::vector<Cycle> cycles;
        auto algo = parmcb::add_multiple_edges_and_self_loops_support<Graph, Weight, Out>(
                parmcb::mcb_sva_horton_trees<Graph, Weight, Out>);
        CHECK(algo(g, weight, std::back_inserter(cycles)) == doctest::Approx(expected));
        CHECK(parmcb::is_undirected_cycle_basis(g, cycles));
#ifdef PARMCB_HAVE_TBB
        std::vector<Cycle> cycles2;
        auto algo2 = parmcb::add_multiple_edges_and_self_loops_support_tbb<Graph, Weight, Out>(
                parmcb::mcb_sva_horton_trees_tbb<Graph, Weight, Out>);
        CHECK(algo2(g, weight, std::back_inserter(cycles2)) == doctest::Approx(expected));
        CHECK(parmcb::is_undirected_cycle_basis(g, cycles2));
#endif
    }
}

TEST_CASE("the trees of all the vertices work with a list graph, and with disconnected graphs") {
    std::mt19937 rng(23);
    for (int iteration = 0; iteration < 40; iteration++) {
        // two components, and an isolated vertex
        const std::size_t n = 12;
        auto first = oracle::random_edges(rng, 5, 8, true, 5);
        auto second = oracle::random_edges(rng, 5, 8, true, 5);
        std::vector<oracle::EdgeSpec> edges = first;
        for (auto e : second) {
            e.s += 5;
            e.t += 5;
            edges.push_back(e);
        }
        const double expected = oracle::minimum_cycle_basis_weight_gf2(n, edges);
        ListGraph g = make_graph<ListGraph>(n, edges);
        std::vector<std::list<graph_traits<ListGraph>::edge_descriptor>> cycles;
        const double w = parmcb::mcb_sva_horton_trees(g, get(edge_weight, g), std::back_inserter(cycles));
        CHECK(w == doctest::Approx(expected));
        CHECK(parmcb::is_undirected_cycle_basis(g, cycles));
    }
}

TEST_CASE("the trees of all the vertices give the same weight as the other collections and the signed graph") {
    std::mt19937 rng(24);
    for (int iteration = 0; iteration < 25; iteration++) {
        const std::size_t n = 20 + rng() % 30;
        auto edges = oracle::random_edges(rng, n, n + rng() % 60, true, 9);
        Graph g = make_graph<Graph>(n, edges);
        auto weight = get(edge_weight, g);
        std::vector<Cycle> a, b, c, d;
        const double horton = parmcb::mcb_sva_horton_trees(g, weight, std::back_inserter(a));
        INFO("iteration " << iteration << " n=" << n << " m=" << edges.size());
        CHECK(horton == doctest::Approx(parmcb::mcb_sva_signed(g, weight, std::back_inserter(b))));
        CHECK(horton == doctest::Approx(parmcb::mcb_sva_fvs_trees(g, weight, std::back_inserter(c))));
        CHECK(horton == doctest::Approx(parmcb::mcb_sva_iso_trees(g, weight, std::back_inserter(d))));
        CHECK(parmcb::is_undirected_cycle_basis(g, a));
    }
}

#ifdef PARMCB_HAVE_TBB
/*
 * The trees and the candidate cycles are in the same order, so the parallel version has the same cycles.
 */
TEST_CASE("the parallel version of the trees of all the vertices gives the same cycles") {
    std::mt19937 rng(25);
    for (int iteration = 0; iteration < 20; iteration++) {
        const std::size_t n = 20 + rng() % 40;
        auto edges = oracle::random_edges(rng, n, n + rng() % 80, true, 4);
        Graph g = make_graph<Graph>(n, edges);
        auto weight = get(edge_weight, g);
        std::vector<Cycle> a, b;
        const double wa = parmcb::mcb_sva_horton_trees(g, weight, std::back_inserter(a));
        const double wb = parmcb::mcb_sva_horton_trees_tbb(g, weight, std::back_inserter(b));
        INFO("iteration " << iteration << " n=" << n << " m=" << edges.size());
        CHECK(wa == wb);
        CHECK(a == b);
    }
}
#endif

/*
 * The collection of Horton is the largest one: it has at least the candidate cycles of the others.
 */
#ifdef PARMCB_PROFILING
#include <parmcb/profile.hpp>
TEST_CASE("the collection of Horton has more candidate cycles than the others") {
    std::mt19937 rng(26);
    auto edges = oracle::random_edges(rng, 40, 90, true, 7);
    Graph g = make_graph<Graph>(40, edges);
    auto weight = get(edge_weight, g);
    auto &r = parmcb::profile::Recorder::instance();
    std::vector<Cycle> out;

    parmcb::profile::reset();
    parmcb::mcb_sva_horton_trees(g, weight, std::back_inserter(out));
    const auto horton_trees = r.counter(parmcb::profile::COUNTER_TREES_BUILT);
    const auto horton_candidates = r.counter(parmcb::profile::COUNTER_CANDIDATES);
    CHECK(horton_trees == num_vertices(g));

    parmcb::profile::reset();
    out.clear();
    parmcb::mcb_sva_fvs_trees(g, weight, std::back_inserter(out));
    CHECK(r.counter(parmcb::profile::COUNTER_TREES_BUILT) < horton_trees);
    CHECK(r.counter(parmcb::profile::COUNTER_CANDIDATES) <= horton_candidates);
}
#endif
