//    Copyright (C) Dimitrios Michail 2019 - 2026.
// Distributed under the Boost Software License, Version 1.0.
//    (See accompanying file LICENSE_1_0.txt or copy at
//          https://www.boost.org/LICENSE_1_0.txt)

#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"

#include <map>
#include <random>
#include <set>
#include <vector>

#include <boost/graph/adjacency_list.hpp>

#include <parmcb/config.hpp>
#include <parmcb/detail/cycles.hpp>
#include <parmcb/detail/fvs.hpp>
#include <parmcb/sptrees.hpp>

/*
 * The fast update of the parities of the shortest path trees, and the lookup of the shortest odd cycle which uses it,
 * against the update with a set of edges and the builder of candidate cycles with a set of edges, which find the same
 * with a slower method.
 */

using namespace boost;
typedef adjacency_list<vecS, vecS, undirectedS, no_property, property<edge_weight_t, double>> Graph;
typedef graph_traits<Graph>::edge_descriptor Edge;
typedef graph_traits<Graph>::vertex_descriptor Vertex;
typedef parmcb::SPTree<Graph, property_map<Graph, edge_weight_t>::type> Tree;

static Graph random_graph(std::mt19937 &rng, std::size_t n, std::size_t m, int max_weight) {
    Graph g(n);
    std::set<std::pair<std::size_t, std::size_t>> used;
    for (std::size_t i = 0; i < m; i++) {
        std::size_t a = rng() % n, b = rng() % n;
        if (a == b || !used.insert({ std::min(a, b), std::max(a, b) }).second)
            continue;
        add_edge(a, b, static_cast<double>(1 + rng() % max_weight), g);
    }
    return g;
}

static std::set<Edge> random_edges(std::mt19937 &rng, const Graph &g, unsigned percent) {
    std::set<Edge> result;
    graph_traits<Graph>::edge_iterator ei, ee;
    for (boost::tie(ei, ee) = edges(g); ei != ee; ++ei)
        if (rng() % 100 < percent)
            result.insert(*ei);
    return result;
}

TEST_CASE("fast update of the parities gives the parities of the update with a set of edges") {
    typedef property_map<Graph, edge_weight_t>::type WeightMap;
    std::mt19937 rng(1);
    for (int it = 0; it < 60; it++) {
        const std::size_t n = 2 + rng() % 25;
        Graph g = random_graph(rng, n, n + rng() % (3 * n), 6);
        auto weight = get(edge_weight, g);
        auto index_map = get(vertex_index, g);

        std::map<Edge, std::size_t> ids;
        graph_traits<Graph>::edge_iterator ei, ee;
        for (boost::tie(ei, ee) = edges(g); ei != ee; ++ei)
            ids.emplace(*ei, ids.size());
        auto edge_id = [&ids](const Edge &e) {
            return ids.at(e);
        };

        // all the trees in the same arrays, as the lookup does it
        std::vector<std::shared_ptr<Tree>> reference_trees, fast_trees;
        for (std::size_t source = 0; source < n; source++) {
            reference_trees.push_back(std::make_shared<Tree>(source, g, index_map, weight, source));
            fast_trees.push_back(std::make_shared<Tree>(source, g, index_map, weight, source));
        }
        parmcb::FlatParityForest<Graph, WeightMap> forest(fast_trees, edge_id, ids.size());

        // many supports one after the other with the same trees, to check that the parities are reset
        for (int round = 0; round < 6; round++) {
            const std::set<Edge> signed_edges = random_edges(rng, g, rng() % 100);
            // one more flag, which is never set
            std::vector<std::uint8_t> flags(ids.size() + 1, 0);
            for (const Edge &e : signed_edges)
                flags[ids.at(e)] = 1;

            for (std::size_t source = 0; source < n; source++)
                reference_trees[source]->update_parities(signed_edges);
            // the update of all the trees, and of a part of the trees, which is what the threads do
            if (round % 2 == 0) {
                forest.update(flags);
            } else {
                const std::size_t middle = n / 2;
                forest.update(flags, middle, n);
                forest.update(flags, 0, middle);
            }
            for (std::size_t source = 0; source < n; source++) {
                const Tree &reference = *reference_trees[source];
                const Tree &fast = *fast_trees[source];
                for (std::size_t v = 0; v < n; v++) {
                    INFO("iteration " << it << " source " << source << " round " << round << " vertex " << v);
                    // a vertex which is not reachable from the source of a tree has no node
                    REQUIRE((reference.node(v) == nullptr) == (fast.node(v) == nullptr));
                    if (reference.node(v) != nullptr)
                        CHECK(reference.node(v)->parity() == forest.parity(fast.node(v)->flat_index()));
                }
            }
        }
    }
}

template<bool Parallel, class CyclesBuilder>
static void check_lookup(unsigned seed, int iterations, int max_weight) {
    typedef property_map<Graph, edge_weight_t>::type WeightMap;
    std::mt19937 rng(seed);
    for (int it = 0; it < iterations; it++) {
        const std::size_t n = 4 + rng() % 25;
        Graph g = random_graph(rng, n, n + 2 + rng() % (3 * n), max_weight);
        auto weight = get(edge_weight, g);

        std::vector<std::shared_ptr<parmcb::SPTree<Graph, WeightMap>>> trees;
        std::vector<parmcb::CandidateCycle<Graph, WeightMap>> cycles;
        CyclesBuilder builder;
        builder(g, weight, trees, cycles);
        std::sort(cycles.begin(), cycles.end(), [](const auto &a, const auto &b) {
            return a.weight() < b.weight();
        });
        parmcb::ShortestOddCycleLookup<Graph, WeightMap, Parallel> lookup(g, weight, trees, cycles, true);
        // small parts, so that the graphs of the test also use the parallel parts of the scan, with different sizes
        const std::size_t sizes[][3] = { { 0, 1, 1 }, { 3, 2, 1 }, { 10, 7, 3 }, { 4096, 4096, 256 } };
        const std::size_t *chosen = sizes[it % 4];
        lookup.set_scan_sizes(chosen[0], chosen[1], chosen[2]);
        parmcb::CandidateCycleBuilder<Graph, WeightMap> reference_builder(g, weight);

        // many supports with the same lookup
        for (int round = 0; round < 8; round++) {
            const std::set<Edge> signed_edges = random_edges(rng, g, 5 + rng() % 60);
            auto actual = lookup(signed_edges);

            // the first odd candidate in the sorted order, found with the sets of edges
            for (auto &tree : trees)
                tree->update_parities(signed_edges);
            std::tuple<std::set<Edge>, double, bool> expected;
            for (const auto &c : cycles) {
                auto cc = reference_builder(trees, c, signed_edges, false, 0.0);
                if (std::get<2>(cc)) {
                    expected = cc;
                    break;
                }
            }
            INFO("seed " << seed << " iteration " << it << " round " << round);
            REQUIRE(std::get<2>(actual) == std::get<2>(expected));
            if (std::get<2>(expected)) {
                CHECK(std::get<1>(actual) == std::get<1>(expected));
                // also the parallel lookup returns the cycle of the first candidate which gives one
                CHECK(std::get<0>(actual) == std::get<0>(expected));
            }
        }
    }
}

TEST_CASE("lookup of the shortest odd cycle, sequential, feedback vertex set trees") {
    check_lookup<false, parmcb::detail::FVSCyclesBuilder<Graph, property_map<Graph, edge_weight_t>::type, false>>(2, 120, 3);
}

TEST_CASE("lookup of the shortest odd cycle, sequential, isometric cycles") {
    check_lookup<false, parmcb::detail::ISOCyclesBuilder<Graph, property_map<Graph, edge_weight_t>::type>>(3, 120, 3);
}

#ifdef PARMCB_HAVE_TBB
TEST_CASE("lookup of the shortest odd cycle, parallel scan with many small parts finds the first candidate") {
    typedef property_map<Graph, edge_weight_t>::type WeightMap;
    // many candidates, and many small tasks, so that the tasks of later candidates often finish before the earlier ones
    std::mt19937 rng(77);
    const std::size_t n = 100;
    Graph g = random_graph(rng, n, 3 * n, 3);
    auto weight = get(edge_weight, g);
    std::vector<std::shared_ptr<parmcb::SPTree<Graph, WeightMap>>> trees;
    std::vector<parmcb::CandidateCycle<Graph, WeightMap>> cycles;
    parmcb::detail::HortonCyclesBuilder<Graph, WeightMap, true> builder;
    builder(g, weight, trees, cycles);
    std::stable_sort(cycles.begin(), cycles.end(), [](const auto &a, const auto &b) {
        return a.weight() < b.weight();
    });
    REQUIRE(cycles.size() > 10000);
    parmcb::ShortestOddCycleLookup<Graph, WeightMap, true> lookup(g, weight, trees, cycles, true);
    parmcb::ShortestOddCycleLookup<Graph, WeightMap, false> sequential(g, weight, trees, cycles, true);
    const std::size_t sizes[][3] = { { 0, 16, 2 }, { 0, 64, 4 }, { 50, 100, 1 } };
    for (int round = 0; round < 300; round++) {
        // a support with few edges makes the first odd candidates far from the beginning
        const std::set<Edge> signed_edges = random_edges(rng, g, round % 3 == 0 ? 2 : 5 + rng() % 60);
        const std::size_t *chosen = sizes[round % 3];
        lookup.set_scan_sizes(chosen[0], chosen[1], chosen[2]);
        auto expected = sequential(signed_edges);
        auto actual = lookup(signed_edges);
        INFO("round " << round);
        REQUIRE(std::get<2>(actual) == std::get<2>(expected));
        if (std::get<2>(expected)) {
            CHECK(std::get<1>(actual) == std::get<1>(expected));
            CHECK(std::get<0>(actual) == std::get<0>(expected));
        }
    }
}

TEST_CASE("lookup of the shortest odd cycle, parallel, feedback vertex set trees") {
    check_lookup<true, parmcb::detail::FVSCyclesBuilder<Graph, property_map<Graph, edge_weight_t>::type, true>>(4, 120, 3);
}

TEST_CASE("lookup of the shortest odd cycle, parallel, isometric cycles") {
    check_lookup<true, parmcb::detail::ISOCyclesBuilder<Graph, property_map<Graph, edge_weight_t>::type>>(5, 120, 40);
}
#endif
