//    Copyright (C) Dimitrios Michail 2019 - 2026.
// Distributed under the Boost Software License, Version 1.0.
//    (See accompanying file LICENSE_1_0.txt or copy at
//          https://www.boost.org/LICENSE_1_0.txt)

#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"

#include <cmath>
#include <iterator>
#include <algorithm>
#include <map>
#include <memory>
#include <list>
#include <random>
#include <set>
#include <vector>

#include <boost/graph/adjacency_list.hpp>
#include <boost/graph/connected_components.hpp>
#include <boost/property_map/property_map.hpp>

#include <parmcb/parmcb.hpp>
#include <parmcb/verify.hpp>

#include "directed_oracle.hpp"

/*
 * The 2-approximation with landmarks: the weight is at most twice the minimum for any landmarks, the cycles are a basis
 * of simple cycles, and the sequential and parallel versions give the same cycles with the same seed. The cycles of the
 * landmarks whose two shortest paths share their first edges are needed for the guarantee, and a single landmark makes
 * them necessary.
 */

using namespace boost;
typedef adjacency_list<vecS, vecS, undirectedS, no_property, property<edge_weight_t, double> > Graph;
typedef graph_traits<Graph>::edge_descriptor Edge;
typedef std::list<Edge> Cycle;

static Graph make_graph(std::size_t n, const std::vector<oracle::EdgeSpec> &edges) {
    Graph g(n);
    for (const auto &e : edges)
        add_edge(e.s, e.t, e.w, g);
    return g;
}

static double weight_of(const Graph &g, const std::vector<Cycle> &cycles) {
    double total = 0.0;
    for (const auto &c : cycles)
        for (const auto &e : c)
            total += get(edge_weight, g, e);
    return total;
}

static std::size_t cycle_space_dimension(const Graph &g) {
    std::vector<std::size_t> component(num_vertices(g));
    return num_edges(g) - num_vertices(g) + connected_components(g, &component[0]);
}

static void check_result(const Graph &g, const std::vector<Cycle> &cycles, double reported) {
    CHECK(cycles.size() == cycle_space_dimension(g));
    CHECK(parmcb::is_undirected_cycle_basis(g, cycles));
    for (const auto &c : cycles) {
        std::set<Edge> distinct(c.begin(), c.end());
        CHECK(distinct.size() == c.size());
        CHECK(parmcb::is_cycle(g, c));
    }
    CHECK(reported == doctest::Approx(weight_of(g, cycles)));
}

TEST_CASE("landmark 2-approximation: weight between the minimum and twice the minimum, for any landmarks") {
    std::mt19937 rng(101);
    for (int iteration = 0; iteration < 150; iteration++) {
        const std::size_t n = 3 + rng() % 7;
        // the weights of one are many ties
        auto edges = oracle::random_edges(rng, n, n + 1 + rng() % 10, true, iteration % 3 == 0 ? 1 : 1 + rng() % 6);
        const double minimum = oracle::minimum_cycle_basis_weight_gf2(n, edges);
        Graph g = make_graph(n, edges);
        auto weight = get(edge_weight, g);
        for (std::size_t landmarks : { 0, 1, 2, 3 }) {
            for (std::uint64_t seed : { 1, 2 }) {
                std::vector<Cycle> cycles;
                const double w = parmcb::approx2_mcb_sva_landmark_trees(g, weight, std::back_inserter(cycles), seed, landmarks);
                check_result(g, cycles, w);
                CHECK(w >= minimum - 1e-9);
                CHECK(w <= 2.0 * minimum + 1e-9);
            }
        }
    }
}

TEST_CASE("landmark 2-approximation: larger graphs against the exact algorithm") {
    std::mt19937 rng(102);
    for (int iteration = 0; iteration < 24; iteration++) {
        const std::size_t n = 25 + rng() % 60;
        auto edges = oracle::random_edges(rng, n, n + n / 2 + rng() % (2 * n), true, iteration % 4 == 0 ? 1 : 1 + rng() % 40);
        Graph g = make_graph(n, edges);
        auto weight = get(edge_weight, g);
        std::vector<Cycle> exact_cycles;
        const double exact = parmcb::mcb_sva_horton_trees(g, weight, std::back_inserter(exact_cycles));
        for (std::size_t landmarks : { 0, 1, 4, 12 }) {
            std::vector<Cycle> cycles;
            const double w = parmcb::approx2_mcb_sva_landmark_trees(g, weight, std::back_inserter(cycles), 7 + iteration, landmarks);
            check_result(g, cycles, w);
            CHECK(w >= exact - 1e-9);
            CHECK(w <= 2.0 * exact + 1e-9);
        }
    }
}

TEST_CASE("landmark 2-approximation: threads give the same cycles in the same order, and the seed makes it repeatable") {
    std::mt19937 rng(103);
    for (int iteration = 0; iteration < 12; iteration++) {
        const std::size_t n = 40 + rng() % 60;
        auto edges = oracle::random_edges(rng, n, 2 * n + rng() % n, true, 1 + rng() % 9);
        Graph g = make_graph(n, edges);
        auto weight = get(edge_weight, g);
        for (std::size_t landmarks : { 0, 3 }) {
            std::vector<Cycle> a, b, c;
            const double wa = parmcb::approx2_mcb_sva_landmark_trees(g, weight, std::back_inserter(a), 5, landmarks);
            const double wb = parmcb::approx2_mcb_sva_landmark_trees_tbb(g, weight, std::back_inserter(b), 5, landmarks);
            const double wc = parmcb::approx2_mcb_sva_landmark_trees(g, weight, std::back_inserter(c), 5, landmarks);
            CHECK(wa == wb);
            CHECK(wa == wc);
            std::vector<std::set<Edge>> sa, sb, sc;
            for (const auto &x : a) sa.emplace_back(x.begin(), x.end());
            for (const auto &x : b) sb.emplace_back(x.begin(), x.end());
            for (const auto &x : c) sc.emplace_back(x.begin(), x.end());
            CHECK(sa == sb);
            CHECK(sa == sc);
        }
    }
}

TEST_CASE("landmark 2-approximation: disconnected graphs, trees and tiny graphs") {
    std::mt19937 rng(104);
    for (int iteration = 0; iteration < 40; iteration++) {
        // two or three components of different sizes, with isolated vertices
        std::vector<oracle::EdgeSpec> edges;
        std::size_t offset = 0;
        for (int part = 0; part < 3; part++) {
            const std::size_t size = 1 + rng() % 7;
            auto part_edges = oracle::random_edges(rng, size, size + rng() % 6, true, 1 + rng() % 5);
            for (auto e : part_edges)
                edges.push_back(oracle::EdgeSpec { e.s + offset, e.t + offset, e.w });
            offset += size;
        }
        Graph g = make_graph(offset + 2, edges);
        const double minimum = oracle::minimum_cycle_basis_weight_gf2(offset + 2, edges);
        auto weight = get(edge_weight, g);
        for (std::size_t landmarks : { 0, 1, 2 }) {
            std::vector<Cycle> cycles;
            const double w = parmcb::approx2_mcb_sva_landmark_trees(g, weight, std::back_inserter(cycles), iteration, landmarks);
            check_result(g, cycles, w);
            CHECK(w >= minimum - 1e-9);
            CHECK(w <= 2.0 * minimum + 1e-9);
        }
    }
    // no vertices, a single vertex, an edge, a triangle
    for (std::size_t n : { 0, 1, 2, 3 }) {
        std::vector<oracle::EdgeSpec> edges;
        if (n == 2)
            edges.push_back(oracle::EdgeSpec { 0, 1, 2.0 });
        if (n == 3) {
            edges.push_back(oracle::EdgeSpec { 0, 1, 1.0 });
            edges.push_back(oracle::EdgeSpec { 1, 2, 2.0 });
            edges.push_back(oracle::EdgeSpec { 2, 0, 4.0 });
        }
        Graph g = make_graph(n, edges);
        std::vector<Cycle> cycles;
        const double w = parmcb::approx2_mcb_sva_landmark_trees(g, get(edge_weight, g), std::back_inserter(cycles), 1);
        CHECK(w == (n == 3 ? 7.0 : 0.0));
        CHECK(cycles.size() == (n == 3 ? 1u : 0u));
    }
}

/*
 * With one landmark most of the cycles of the landmark are closed walks whose two paths share their first edges, and the
 * cycles of the other vertices are only the ones at their bunch. If those closed walks were dropped the collection would
 * not contain a basis. All the graphs have to give a basis of the full dimension.
 */
TEST_CASE("landmark 2-approximation: one landmark relies on the cycles of closed walks") {
    std::mt19937 rng(105);
    std::size_t spanning_failures = 0;
    for (int iteration = 0; iteration < 120; iteration++) {
        const std::size_t n = 12 + rng() % 25;
        auto edges = oracle::random_edges(rng, n, n + 3 + rng() % (2 * n), true, 1 + rng() % 4);
        Graph g = make_graph(n, edges);
        auto weight = get(edge_weight, g);
        std::vector<Cycle> exact_cycles, cycles;
        const double exact = parmcb::mcb_sva_horton_trees(g, weight, std::back_inserter(exact_cycles));
        const double w = parmcb::approx2_mcb_sva_landmark_trees(g, weight, std::back_inserter(cycles), iteration, 1);
        if (cycles.size() != cycle_space_dimension(g) || !parmcb::is_undirected_cycle_basis(g, cycles))
            spanning_failures++;
        else
            CHECK(w <= 2.0 * exact + 1e-9);
    }
    CHECK(spanning_failures == 0);
}

/*
 * Graphs with two landmarks for which the cycles of the other vertices and the cycles of the landmarks without the closed
 * walks do not span the cycle space. They were found by searching random graphs, and the closed walks of the landmarks
 * are what makes the collection contain a basis.
 */
TEST_CASE("landmark 2-approximation: graphs where the closed walks of the landmarks are needed to span the cycle space") {
    struct Case {
        std::size_t n;
        std::uint64_t seed;
        std::size_t landmarks;
        std::vector<oracle::EdgeSpec> edges;
    };
    const std::vector<Case> cases = {
        { 9, 153, 2, { {1,6,1}, {0,8,1}, {1,7,1}, {4,8,1}, {5,3,1}, {3,8,1}, {7,0,1}, {0,1,1}, {2,6,1}, {6,5,1}, {6,7,1} } },
        { 7, 3724, 2, { {3,0,7}, {6,0,6}, {3,5,9}, {1,4,7}, {2,3,1}, {1,2,1}, {5,6,9}, {1,5,4}, {1,0,1}, {6,2,6}, {5,4,2}, {6,1,8}, {6,3,8}, {0,2,8} } },
        { 9, 486, 2, { {2,6,1}, {4,3,1}, {1,4,1}, {5,8,1}, {4,0,1}, {7,0,1}, {2,7,1}, {2,1,1}, {8,6,1}, {8,2,1}, {5,6,1} } },
    };
    for (const auto &c : cases) {
        Graph g = make_graph(c.n, c.edges);
        const double minimum = oracle::minimum_cycle_basis_weight_gf2(c.n, c.edges);
        std::vector<Cycle> cycles, threads;
        const double w = parmcb::approx2_mcb_sva_landmark_trees(g, get(edge_weight, g), std::back_inserter(cycles), c.seed, c.landmarks);
        check_result(g, cycles, w);
        CHECK(w >= minimum - 1e-9);
        CHECK(w <= 2.0 * minimum + 1e-9);
        const double wt = parmcb::approx2_mcb_sva_landmark_trees_tbb(g, get(edge_weight, g), std::back_inserter(threads), c.seed, c.landmarks);
        CHECK(wt == w);
    }
}

/*
 * The collection of the builder is the one of the paper, computed here independently with all pairs of distances: for a
 * landmark all the edges outside its tree, and for any other vertex u the edges outside its tree which touch bunch(u),
 * the vertices which are closer to u than any landmark, whose paths do not start with the same edge.
 */
TEST_CASE("landmark collection: the candidate cycles are the ones of the landmarks and of the bunches") {
    typedef property_map<Graph, edge_weight_t>::type WeightMap;
    std::mt19937 rng(108);
    for (int iteration = 0; iteration < 60; iteration++) {
        const std::size_t n = 6 + rng() % 30;
        auto specs = oracle::random_edges(rng, n, n + rng() % (2 * n), true, iteration % 3 == 0 ? 1 : 1 + rng() % 6);
        Graph g = make_graph(n, specs);
        WeightMap weight = get(edge_weight, g);
        const double infinity = 1e300;
        std::vector<std::vector<double>> d(n, std::vector<double>(n, infinity));
        for (std::size_t v = 0; v < n; v++)
            d[v][v] = 0.0;
        for (const auto &e : specs)
            d[e.s][e.t] = d[e.t][e.s] = std::min(d[e.s][e.t], e.w);
        for (std::size_t k = 0; k < n; k++)
            for (std::size_t i = 0; i < n; i++)
                for (std::size_t j = 0; j < n; j++)
                    d[i][j] = std::min(d[i][j], d[i][k] + d[k][j]);

        for (std::size_t requested : { 0, 1, 3 }) {
            parmcb::detail::LandmarkCyclesBuilder<Graph, WeightMap, false> builder(11 + iteration, requested);
            std::vector<std::shared_ptr<parmcb::SPTree<Graph, WeightMap>>> trees;
            std::vector<parmcb::CandidateCycle<Graph, WeightMap>> cycles;
            builder(g, weight, trees, cycles);
            const auto &landmarks = builder.landmark_vertices();
            if (requested > 0)
                CHECK(landmarks.size() == std::min(requested, n));
            std::vector<double> nearest(n, infinity);
            std::vector<bool> is_landmark(n, false);
            for (std::size_t s : landmarks) {
                is_landmark[s] = true;
                for (std::size_t v = 0; v < n; v++)
                    nearest[v] = std::min(nearest[v], d[s][v]);
            }
            // the cycles of the builder, by tree and edge
            std::map<std::pair<std::size_t, Edge>, parmcb::CandidateCycle<Graph, WeightMap>> found;
            for (const auto &c : cycles)
                CHECK(found.emplace(std::make_pair(c.tree(), c.edge()), c).second);
            std::size_t expected_count = 0;
            for (std::size_t u = 0; u < n; u++) {
                auto &tree = *trees[u];
                auto er = boost::edges(g);
                for (auto it = er.first; it != er.second; ++it) {
                    const Edge e = *it;
                    const std::size_t a = source(e, g), b = target(e, g);
                    auto na = tree.node(vertex(a, g)), nb = tree.node(vertex(b, g));
                    bool in_collection = false, degenerate = false;
                    const bool tree_edge = (na != nullptr && na->has_pred() && na->pred() == e)
                            || (nb != nullptr && nb->has_pred() && nb->pred() == e);
                    if (na != nullptr && nb != nullptr && !tree_edge) {
                        const bool same_first = tree.first(vertex(a, g)) == tree.first(vertex(b, g));
                        if (is_landmark[u]) {
                            in_collection = true;
                            degenerate = same_first;
                        } else if (!same_first && (d[u][a] < nearest[u] || d[u][b] < nearest[u])) {
                            in_collection = true;
                        }
                    }
                    auto f = found.find(std::make_pair(u, e));
                    CHECK((f != found.end()) == in_collection);
                    if (in_collection)
                        expected_count++;
                    if (in_collection && f != found.end()) {
                        CHECK(f->second.degenerate() == degenerate);
                        // the weight is the one of the cycle, without the shared part
                        std::vector<Edge> source_path, target_path;
                        tree.cycle_paths(e, source_path, target_path);
                        double w = get(weight, e);
                        for (const Edge &p : source_path)
                            w += get(weight, p);
                        for (const Edge &p : target_path)
                            w += get(weight, p);
                        CHECK(f->second.weight() == doctest::Approx(w));
                    }
                }
            }
            CHECK(cycles.size() == expected_count);
        }
    }
}

TEST_CASE("shortest path tree: the pruned tree keeps the paths to the vertices and the cycles of the edges between them") {
    std::mt19937 rng(106);
    for (int iteration = 0; iteration < 60; iteration++) {
        const std::size_t n = 10 + rng() % 30;
        auto edges = oracle::random_edges(rng, n, n + 5 + rng() % (2 * n), true, 1 + rng() % 5);
        Graph g = make_graph(n, edges);
        auto weight = get(edge_weight, g);
        auto index = get(vertex_index, g);
        typedef parmcb::SPTree<Graph, property_map<Graph, edge_weight_t>::type> Tree;
        const std::size_t root = rng() % n;
        Tree tree(0, g, index, weight, vertex(root, g));
        // the full tree: parents of every vertex
        std::vector<std::size_t> kept_vertices;
        for (std::size_t v = 0; v < n; v++)
            if (rng() % 3 == 0)
                kept_vertices.push_back(v);
        // which vertices must remain: the ones on the paths to the chosen vertices
        std::set<std::size_t> expected = { root };
        for (std::size_t v : kept_vertices) {
            auto node = tree.node(vertex(v, g));
            std::size_t x = v;
            while (node != nullptr && !expected.count(x) ) {
                expected.insert(x);
                if (!node->has_pred())
                    break;
                x = index[opposite(node->pred(), vertex(x, g), g)];
                node = tree.node(vertex(x, g));
            }
        }
        // the weights and the paths of the chosen vertices before the pruning
        std::vector<double> before(n, -1.0);
        for (std::size_t v : kept_vertices)
            if (tree.node(vertex(v, g)) != nullptr)
                before[v] = tree.node(vertex(v, g))->weight();
        std::vector<graph_traits<Graph>::vertex_descriptor> vertices;
        for (std::size_t v : kept_vertices)
            vertices.push_back(vertex(v, g));
        tree.keep_paths_to(vertices);
        for (std::size_t v = 0; v < n; v++) {
            const bool present = tree.node(vertex(v, g)) != nullptr;
            // vertices of other components do not have nodes at all
            if (expected.count(v))
                CHECK(present);
            else
                CHECK(!present);
        }
        for (std::size_t v : kept_vertices) {
            if (before[v] >= 0.0)
                CHECK(tree.node(vertex(v, g))->weight() == before[v]);
        }
        // the parities can be updated on the pruned tree, and are the ones of the signed edges on the paths
        std::set<Edge> signed_edges;
        auto er = boost::edges(g);
        std::map<Edge, std::size_t> ids;
        for (auto it = er.first; it != er.second; ++it) {
            ids.emplace(*it, ids.size());
            if (rng() % 2)
                signed_edges.insert(*it);
        }
        std::vector<std::shared_ptr<Tree>> one_tree = { std::make_shared<Tree>(tree) };
        parmcb::FlatParityForest<Graph, property_map<Graph, edge_weight_t>::type> forest(one_tree, [&ids](const Edge &e) { return ids.at(e); }, ids.size());
        // one more flag, which is never set
        std::vector<std::uint8_t> flags(ids.size() + 1, 0);
        for (const Edge &e : signed_edges)
            flags[ids.at(e)] = 1;
        forest.update(flags);
        for (std::size_t v : expected) {
            auto node = tree.node(vertex(v, g));
            bool parity = false;
            auto x = vertex(v, g);
            while (node->has_pred()) {
                parity ^= signed_edges.count(node->pred()) > 0;
                x = opposite(node->pred(), x, g);
                node = tree.node(x);
            }
            CHECK(forest.parity(one_tree[0]->node(vertex(v, g))->flat_index()) == parity);
        }
    }
}

TEST_CASE("shortest path tree: the cycle of an edge whose paths share their first edges goes through the last shared vertex") {
    std::mt19937 rng(107);
    std::size_t shared = 0;
    for (int iteration = 0; iteration < 80; iteration++) {
        const std::size_t n = 8 + rng() % 25;
        auto edges = oracle::random_edges(rng, n, n + 4 + rng() % (2 * n), true, 1 + rng() % 4);
        Graph g = make_graph(n, edges);
        auto weight = get(edge_weight, g);
        auto index = get(vertex_index, g);
        typedef parmcb::SPTree<Graph, property_map<Graph, edge_weight_t>::type> Tree;
        Tree tree(0, g, index, weight, vertex(rng() % n, g));
        auto er = boost::edges(g);
        for (auto it = er.first; it != er.second; ++it) {
            const Edge e = *it;
            auto a = tree.node(source(e, g)), b = tree.node(target(e, g));
            if (a == nullptr || b == nullptr)
                continue;
            if ((a->has_pred() && a->pred() == e) || (b->has_pred() && b->pred() == e))
                continue;
            std::vector<Edge> source_path, target_path;
            tree.cycle_paths(e, source_path, target_path);
            Cycle cycle = { e };
            cycle.insert(cycle.end(), source_path.begin(), source_path.end());
            cycle.insert(cycle.end(), target_path.begin(), target_path.end());
            // always a simple cycle
            std::set<Edge> distinct(cycle.begin(), cycle.end());
            CHECK(distinct.size() == cycle.size());
            CHECK(parmcb::is_cycle(g, cycle));
            const bool same_first = tree.first(source(e, g)) == tree.first(target(e, g));
            if (same_first)
                shared++;
        }
    }
    CHECK(shared > 100);
}
