//    Copyright (C) Dimitrios Michail 2019 - 2026.
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE_1_0.txt or copy at
// http://www.boost.org/LICENSE_1_0.txt)

#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"

#include <map>
#include <random>
#include <vector>

#include <boost/graph/adjacency_list.hpp>
#include <boost/graph/connected_components.hpp>
#include <boost/graph/properties.hpp>
#include <boost/property_map/function_property_map.hpp>

#include <parmcb/parmcb.hpp>
#include <parmcb/detail/cycles.hpp>
#include "directed_oracle.hpp"

using namespace boost;
typedef adjacency_list<vecS, vecS, undirectedS, no_property, property<edge_weight_t, double> > Graph;
typedef adjacency_list<listS, vecS, undirectedS, no_property, property<edge_weight_t, double> > ListGraph;

namespace reference {

/*
 * The detection of the isometric cycles of the library before it was rewritten with flat arrays and a union-find
 * structure: a graph with a vertex per representation of a cycle, whose connected components are the cycles. It is
 * kept here as the reference of the tests. The trees are given.
 */
template<class Graph, class WeightMap>
void isometric_cycles(const Graph &g, const WeightMap &weight_map,
        std::vector<std::shared_ptr<parmcb::SPTree<Graph, WeightMap>>> &trees,
        std::vector<parmcb::CandidateCycle<Graph, WeightMap>> &cycles) {
    using namespace parmcb;
    typedef typename boost::property_map<Graph, boost::vertex_index_t>::type VertexIndexMapType;
    typedef typename boost::graph_traits<Graph>::vertex_iterator VertexIt;
    typedef typename boost::graph_traits<Graph>::edge_descriptor Edge;
    typedef typename boost::property_traits<WeightMap>::value_type WeightType;
    const VertexIndexMapType &index_map = boost::get(boost::vertex_index, g);
    std::vector<std::size_t> trees_index_map(boost::num_vertices(g));
    {
        VertexIt ui, uiend;
        std::size_t i = 0;
        for (boost::tie(ui, uiend) = boost::vertices(g); ui != uiend; ++ui) {
            trees_index_map[index_map[*ui]] = i++;
        }
    }

                /*
                 * Build all of Horton's candidate cycles
                 */
                std::vector<CandidateCycle<Graph, WeightMap>> allcycles;
                for (const auto &tree : trees) {
                    std::vector<CandidateCycle<Graph, WeightMap>> tree_cycles = (*tree).create_candidate_cycles();
                    allcycles.insert(allcycles.end(), tree_cycles.begin(), tree_cycles.end());
                }

                /*
                 * Create graph with candidate cycles
                 */
                typedef boost::property<boost::tree_t, std::size_t> TreeVertexProperty;
                typedef boost::property<boost::edge_t, Edge, TreeVertexProperty> EdgeVertexProperty;
                typedef boost::property<boost::bad_t, bool, EdgeVertexProperty> BadVertexProperty;
                typedef boost::adjacency_list<boost::vecS, boost::vecS, boost::undirectedS, BadVertexProperty> graph_t;
                typedef typename boost::graph_traits<graph_t>::vertex_descriptor vertex_descriptor;
                typedef typename boost::graph_traits<graph_t>::vertex_iterator vertex_iterator;

                graph_t cycles_g;
                typename boost::property_map<graph_t, boost::tree_t>::type tree_map = boost::get(boost::tree_t(),
                        cycles_g);
                typename boost::property_map<graph_t, boost::edge_t>::type edge_map = boost::get(boost::edge_t(),
                        cycles_g);
                typename boost::property_map<graph_t, boost::bad_t>::type bad_map = boost::get(boost::bad_t(),
                        cycles_g);

                std::map<std::pair<std::size_t, Edge>, vertex_descriptor> cycle_to_vertex;
                for (const auto &cc : allcycles) {
                    // first check that this is indeed a circuit
                    parmcb::SPTree<Graph, WeightMap> &tree_x = *(trees[cc.tree()]);
                    auto u = boost::source(cc.edge(), g);
                    auto v = boost::target(cc.edge(), g);
                    auto first_x_u = tree_x.first(u);
                    auto first_x_v = tree_x.first(v);

                    if (first_x_u == first_x_v) {
                        continue;
                    }

                    // we are a circuit, add graph node
                    vertex_descriptor newv = boost::add_vertex(cycles_g);
                    cycle_to_vertex[std::make_pair(cc.tree(), cc.edge())] = newv;
                    boost::put(tree_map, newv, cc.tree());
                    boost::put(edge_map, newv, cc.edge());
                    boost::put(bad_map, newv, false);
                }

                vertex_iterator alli, alliend;
                for (boost::tie(alli, alliend) = boost::vertices(cycles_g); alli != alliend; ++alli) {

                    // check that we are a circuit
                    auto tree = boost::get(tree_map, *alli);
                    auto e = boost::get(edge_map, *alli);

                    parmcb::SPTree<Graph, WeightMap> &tree_x = *(trees[tree]);
                    auto x = tree_x.source();
                    auto u = boost::source(e, g);
                    auto v = boost::target(e, g);

                    auto first_x_u = tree_x.first(u);
                    auto first_x_v = tree_x.first(v);

                    if (first_x_u == first_x_v) {
                        continue;
                    }

                    // we are a circuit
                    if (x == u) {
                        boost::add_edge(*alli, cycle_to_vertex[std::make_pair(trees_index_map[index_map[v]], e)],
                                cycles_g);
                    } else {
                        auto xprime = tree_x.first(u);
                        parmcb::SPTree<Graph, WeightMap> &tree_xprime = *(trees[trees_index_map[index_map[xprime]]]);
                        auto first_xprime_v = tree_xprime.first(v);

                        if (x == first_xprime_v) {
                            boost::add_edge(*alli,
                                    cycle_to_vertex[std::make_pair(trees_index_map[index_map[xprime]], e)], cycles_g);
                        } else {
                            parmcb::SPTree<Graph, WeightMap> &tree_v = *(trees[trees_index_map[index_map[v]]]);
                            auto first_v_xprime = tree_v.first(xprime);
                            if (u == first_v_xprime) {
                                boost::add_edge(*alli,
                                        cycle_to_vertex[std::make_pair(trees_index_map[index_map[v]],
                                                tree_x.node(xprime)->pred())], cycles_g);
                            } else {
                                boost::put(bad_map, *alli, true);
                            }
                        }
                    }
                }

                /*
                 * Find components
                 */
                std::vector<std::size_t> components(boost::num_vertices(cycles_g));
                boost::function_property_map<parmcb::detail::VertexIndexFunctor<graph_t, std::size_t>,
                        vertex_descriptor, std::size_t&> components_map(
                        parmcb::detail::VertexIndexFunctor<graph_t, std::size_t>(components,
                                boost::get(boost::vertex_index, cycles_g)));
                std::size_t num_components = boost::connected_components(cycles_g, components_map);

                std::vector<bool> is_bad_component(num_components, false);
                for (boost::tie(alli, alliend) = boost::vertices(cycles_g); alli != alliend; ++alli) {
                    auto v = *alli;
                    std::size_t component = boost::get(components_map, v);
                    is_bad_component[component] = is_bad_component[component] || boost::get(bad_map, v);
                }

                std::vector<bool> is_in_output(num_components, false);
                for (boost::tie(alli, alliend) = boost::vertices(cycles_g); alli != alliend; ++alli) {
                    auto v = *alli;
                    std::size_t component = boost::get(components_map, v);
                    if (!is_bad_component[component] && !is_in_output[component]) {
                        auto tree = boost::get(tree_map, v);
                        auto e = boost::get(edge_map, v);
                        parmcb::SPTree<Graph, WeightMap> &tree_v = *(trees[tree]);

                        std::shared_ptr<SPNode<Graph, WeightMap>> spnode_v = tree_v.node(boost::source(e, g));
                        if (spnode_v == nullptr) {
                            continue;
                        }
                        std::shared_ptr<SPNode<Graph, WeightMap>> spnode_u = tree_v.node(boost::target(e, g));
                        if (spnode_u == nullptr) {
                            continue;
                        }

                        WeightType cycle_weight = boost::get(weight_map, e) + spnode_v->weight() + spnode_u->weight();
                        cycles.emplace_back(tree, e, cycle_weight);
                        is_in_output[component] = true;
                    }
                }
}

} // reference

template<class G>
static G make_graph(std::size_t n, const std::vector<oracle::EdgeSpec> &edges) {
    G g(n);
    for (const auto &e : edges)
        add_edge(e.s, e.t, e.w, g);
    return g;
}

template<class G>
static void compare(const G &g) {
    typedef typename property_map<G, edge_weight_t>::const_type WM;
    typedef parmcb::SPTree<G, WM> Tree;
    WM weight = get(edge_weight, g);
    std::vector<std::shared_ptr<Tree>> trees_a, trees_b;
    std::vector<parmcb::CandidateCycle<G, WM>> a, b;

    parmcb::detail::ISOCyclesBuilder<G, WM, false> builder;
    builder(g, weight, trees_a, a);

    std::size_t i = 0;
    typename graph_traits<G>::vertex_iterator vi, vend;
    for (boost::tie(vi, vend) = vertices(g); vi != vend; ++vi, ++i)
        trees_b.push_back(std::make_shared<Tree>(i, g, get(vertex_index, g), weight, *vi));
    reference::isometric_cycles<G, WM>(g, weight, trees_b, b);

    REQUIRE(a.size() == b.size());
    for (std::size_t j = 0; j < a.size(); j++) {
        CHECK(a[j].tree() == b[j].tree());
        CHECK(a[j].edge() == b[j].edge());
        CHECK(a[j].weight() == b[j].weight());
    }

#ifdef PARMCB_HAVE_TBB
    // the parallel version gives the same cycles in the same order
    std::vector<std::shared_ptr<Tree>> trees_c;
    std::vector<parmcb::CandidateCycle<G, WM>> c;
    parmcb::detail::ISOCyclesBuilder<G, WM, true> parallel_builder;
    parallel_builder(g, weight, trees_c, c);
    REQUIRE(a.size() == c.size());
    for (std::size_t j = 0; j < a.size(); j++) {
        CHECK(a[j].tree() == c[j].tree());
        CHECK(a[j].edge() == c[j].edge());
    }
#endif
}

/*
 * The new detection gives exactly the same cycles, in the same order, as the old one.
 */
TEST_CASE("the isometric cycles are the same as with the reference detection, on random graphs") {
    std::mt19937 rng(71);
    for (int iteration = 0; iteration < 150; iteration++) {
        const std::size_t n = 3 + rng() % 40;
        auto edges = oracle::random_edges(rng, n, n + rng() % (3 * n), true, 1 + rng() % 9);
        INFO("iteration " << iteration << " n=" << n << " m=" << edges.size());
        Graph g = make_graph<Graph>(n, edges);
        compare(g);
    }
}

TEST_CASE("the isometric cycles are the same as with the reference detection, with unit weights and many ties") {
    std::mt19937 rng(72);
    for (int iteration = 0; iteration < 80; iteration++) {
        const std::size_t n = 4 + rng() % 30;
        auto edges = oracle::random_edges(rng, n, n + rng() % (4 * n), true, 1);
        INFO("iteration " << iteration << " n=" << n << " m=" << edges.size());
        Graph g = make_graph<Graph>(n, edges);
        compare(g);
    }
}

TEST_CASE("the isometric cycles are the same as with the reference detection, with listS edges") {
    std::mt19937 rng(73);
    for (int iteration = 0; iteration < 40; iteration++) {
        const std::size_t n = 4 + rng() % 25;
        auto edges = oracle::random_edges(rng, n, n + rng() % (3 * n), true, 5);
        INFO("iteration " << iteration << " n=" << n << " m=" << edges.size());
        ListGraph g = make_graph<ListGraph>(n, edges);
        compare(g);
    }
}

TEST_CASE("the isometric cycles are the same as with the reference detection, on special graphs") {
    // grid: the isometric cycles are the squares
    const std::size_t s = 7;
    Graph grid(s * s);
    for (std::size_t i = 0; i < s; i++)
        for (std::size_t j = 0; j < s; j++) {
            if (i + 1 < s)
                add_edge(i * s + j, (i + 1) * s + j, 1.0, grid);
            if (j + 1 < s)
                add_edge(i * s + j, i * s + j + 1, 1.0, grid);
        }
    compare(grid);

    // complete graph: triangles
    Graph complete(8);
    for (std::size_t i = 0; i < 8; i++)
        for (std::size_t j = i + 1; j < 8; j++)
            add_edge(i, j, 1.0, complete);
    compare(complete);

    // disconnected graph, a tree and an isolated vertex
    Graph parts(12);
    add_edge(0, 1, 1.0, parts); add_edge(1, 2, 1.0, parts); add_edge(2, 0, 1.0, parts);
    add_edge(3, 4, 2.0, parts); add_edge(4, 5, 2.0, parts); add_edge(5, 6, 2.0, parts); add_edge(6, 3, 2.0, parts);
    add_edge(7, 8, 1.0, parts); add_edge(8, 9, 1.0, parts);
    compare(parts);

    Graph empty;
    compare(empty);
}

/*
 * The first vertex of the path from the root of a tree to a vertex, which is used to find the representations of a
 * cycle, is found by walking the path of the tree in the other direction.
 */
TEST_CASE("the first vertex of the paths of a tree is the neighbour of the root on the path") {
    std::mt19937 rng(74);
    for (int iteration = 0; iteration < 60; iteration++) {
        const std::size_t n = 3 + rng() % 40;
        auto edges = oracle::random_edges(rng, n, n + rng() % (3 * n), iteration % 2 == 0, 1 + rng() % 4);
        Graph g = make_graph<Graph>(n, edges);
        auto weight = get(edge_weight, g);
        typedef parmcb::SPTree<Graph, decltype(weight)> Tree;
        for (std::size_t r = 0; r < n; r += 1 + n / 8) {
            Tree tree(r, g, get(vertex_index, g), weight, vertex(r, g));
            for (std::size_t v = 0; v < n; v++) {
                auto node = tree.node(vertex(v, g));
                if (node == nullptr)
                    continue;
                // walk to the root
                std::size_t w = v, previous = v;
                while (tree.node(vertex(w, g))->has_pred()) {
                    previous = w;
                    w = boost::opposite(tree.node(vertex(w, g))->pred(), vertex(w, g), g);
                }
                CHECK(w == r);
                CHECK(tree.first(vertex(v, g)) == vertex(v == r ? r : previous, g));
            }
        }
    }
}

/*
 * The buffers of the searches are reused by the following searches of a thread, which have another size.
 */
TEST_CASE("searches of graphs of different sizes in a sequence give the same trees as separate searches") {
    std::mt19937 rng(75);
    typedef property_map<Graph, edge_weight_t>::type WM;
    typedef parmcb::SPTree<Graph, WM> Tree;
    for (int iteration = 0; iteration < 40; iteration++) {
        const std::size_t n = 3 + rng() % (iteration % 2 ? 50 : 8);
        auto edges = oracle::random_edges(rng, n, n + rng() % (2 * n), true, 3);
        Graph g = make_graph<Graph>(n, edges);
        WM weight = get(edge_weight, g);
        for (std::size_t r = 0; r < n; r++) {
            Tree t(r, g, get(vertex_index, g), weight, vertex(r, g));
            // the length of a path is the weight of the node, and every tree edge is tight
            for (std::size_t v = 0; v < n; v++) {
                auto node = t.node(vertex(v, g));
                if (node == nullptr || !node->has_pred())
                    continue;
                auto parent = boost::opposite(node->pred(), vertex(v, g), g);
                CHECK(node->weight() == doctest::Approx(t.node(parent)->weight() + get(weight, node->pred())));
            }
        }
    }
}
