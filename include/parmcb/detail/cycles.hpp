#ifndef PARMCB_DETAIL_CYCLES_HPP_
#define PARMCB_DETAIL_CYCLES_HPP_

//    Copyright (C) Dimitrios Michail 2019 - 2026.
// Distributed under the Boost Software License, Version 1.0.
//    (See accompanying file LICENSE_1_0.txt or copy at
//          https://www.boost.org/LICENSE_1_0.txt)

#include <iostream>
#include <map>
#include <parmcb/util.hpp>
#include <parmcb/sptrees.hpp>
#include <parmcb/detail/fvs.hpp>

#ifdef PARMCB_HAVE_TBB
#include <tbb/parallel_for.h>
#include <tbb/parallel_reduce.h>
#endif

#include <boost/graph/connected_components.hpp>

namespace boost {

    struct bad_t {
        typedef boost::vertex_property_tag kind;
    };

    struct tree_t {
        typedef boost::vertex_property_tag kind;
    };

    struct edge_t {
        typedef boost::vertex_property_tag kind;
    };

}

namespace parmcb {

    namespace detail {

        /*
         * The candidate cycles of Horton: a shortest path tree at every vertex, and all the cycles which are made by
         * an edge outside the tree and the two paths to the root. The collection is the largest one, and it contains
         * the ones of the feedback vertex set and of the isometric cycles. The trees have the numbers of the
         * vertices, and the cycles are in the order of the trees, also when the trees are built in parallel.
         */
        template<class Graph, class WeightMap, bool ParallelUsingTBB = false>
        struct HortonCyclesBuilder {

            void operator()(const Graph &g, const WeightMap &weight_map,
                    std::vector<std::shared_ptr<parmcb::SPTree<Graph, WeightMap>>> &trees,
                    std::vector<CandidateCycle<Graph, WeightMap>> &cycles) {
                typedef typename boost::graph_traits<Graph>::vertex_iterator VertexIt;
                std::vector<typename boost::graph_traits<Graph>::vertex_descriptor> vertices;
                VertexIt vi, viend;
                for (boost::tie(vi, viend) = boost::vertices(g); vi != viend; ++vi) {
                    vertices.push_back(*vi);
                }
                compute(g, weight_map, vertices, trees, cycles);
            }

            private:

            template<bool is_tbb_enabled = ParallelUsingTBB>
            static void compute(const Graph &g, const WeightMap &weight_map,
                    const std::vector<typename boost::graph_traits<Graph>::vertex_descriptor> &vertices,
                    std::vector<std::shared_ptr<parmcb::SPTree<Graph, WeightMap>>> &trees,
                    std::vector<CandidateCycle<Graph, WeightMap>> &cycles,
                    typename std::enable_if<!is_tbb_enabled>::type* = 0) {
                for (std::size_t i = 0; i < vertices.size(); i++) {
                    trees.push_back(std::make_shared<parmcb::SPTree<Graph, WeightMap>>(trees.size(), g,
                            boost::get(boost::vertex_index, g), weight_map, vertices[i]));
                }
                for (auto &tree : trees) {
                    std::vector<CandidateCycle<Graph, WeightMap>> tree_cycles = (*tree).create_candidate_cycles();
                    cycles.insert(cycles.end(), tree_cycles.begin(), tree_cycles.end());
                }
            }

            template<bool is_tbb_enabled = ParallelUsingTBB>
            static void compute(const Graph &g, const WeightMap &weight_map,
                    const std::vector<typename boost::graph_traits<Graph>::vertex_descriptor> &vertices,
                    std::vector<std::shared_ptr<parmcb::SPTree<Graph, WeightMap>>> &trees,
                    std::vector<CandidateCycle<Graph, WeightMap>> &cycles,
                    typename std::enable_if<is_tbb_enabled>::type* = 0) {
                const std::size_t first = trees.size();
                trees.resize(first + vertices.size());
                std::vector<std::vector<CandidateCycle<Graph, WeightMap>>> trees_cycles(vertices.size());
                tbb::parallel_for(tbb::blocked_range<std::size_t>(0, vertices.size()),
                        [&](const tbb::blocked_range<std::size_t> &r) {
                            for (std::size_t i = r.begin(); i != r.end(); ++i) {
                                trees[first + i] = std::make_shared<parmcb::SPTree<Graph, WeightMap>>(first + i, g,
                                        boost::get(boost::vertex_index, g), weight_map, vertices[i]);
                                trees_cycles[i] = (*trees[first + i]).create_candidate_cycles();
                            }
                        });
                for (const auto &tc : trees_cycles) {
                    cycles.insert(cycles.end(), tc.begin(), tc.end());
                }
            }
        };

        template<class Graph, class WeightMap, bool ParallelUsingTBB>
        struct FVSCyclesBuilder {

            void operator()(const Graph &g, const WeightMap &weight_map,
                    std::vector<std::shared_ptr<parmcb::SPTree<Graph, WeightMap>>> &trees,
                    std::vector<CandidateCycle<Graph, WeightMap>> &cycles) {
                compute(g, weight_map, trees, cycles);
            }

            private: 

            template<bool is_tbb_enabled = ParallelUsingTBB>
            void compute(const Graph &g, const WeightMap &weight_map,
                    std::vector<std::shared_ptr<parmcb::SPTree<Graph, WeightMap>>> &trees,
                    std::vector<CandidateCycle<Graph, WeightMap>> &cycles,
                    typename std::enable_if<!is_tbb_enabled>::type* = 0) {
                typedef typename boost::graph_traits<Graph>::vertex_descriptor Vertex;

                std::vector<Vertex> feedback_vertex_set;
                parmcb::greedy_fvs(g, std::back_inserter(feedback_vertex_set));
                for (auto v : feedback_vertex_set) {
                    trees.push_back(std::make_shared<parmcb::SPTree<Graph, WeightMap>>(trees.size(), g, boost::get(boost::vertex_index, g), weight_map, v));
                }
                for (auto &tree : trees) {
                    std::vector<CandidateCycle<Graph, WeightMap>> tree_cycles = (*tree).create_candidate_cycles();
                    cycles.insert(cycles.end(), tree_cycles.begin(), tree_cycles.end());
                }
            }

            template<bool is_tbb_enabled = ParallelUsingTBB>
            void compute(const Graph &g, const WeightMap &weight_map,
                    std::vector<std::shared_ptr<parmcb::SPTree<Graph, WeightMap>>> &trees,
                    std::vector<CandidateCycle<Graph, WeightMap>> &cycles,
                    typename std::enable_if<is_tbb_enabled>::type* = 0) {
                typedef typename boost::graph_traits<Graph>::vertex_descriptor Vertex;

                std::vector<Vertex> feedback_vertex_set;
                parmcb::greedy_fvs(g, std::back_inserter(feedback_vertex_set));

                // preallocate an array for parallel access
                trees.resize(feedback_vertex_set.size());

                // preallocate array for cycles per tree                
                std::vector<std::vector<CandidateCycle<Graph, WeightMap>>> trees_cycles;
                trees_cycles.resize(feedback_vertex_set.size());

                // create shortest path trees in parallel
                // also compute cycles per tree
                tbb::parallel_for(tbb::blocked_range<std::size_t>(0, feedback_vertex_set.size()), [&](const tbb::blocked_range<std::size_t> &r) {
                    for (std::size_t i = r.begin(); i != r.end(); ++i) {
                        trees[i] = std::make_shared<parmcb::SPTree<Graph, WeightMap>>(i, g, boost::get(boost::vertex_index, g), weight_map, feedback_vertex_set[i]);
                        trees_cycles[i] = (*trees[i]).create_candidate_cycles();
                    }
                });

                for(const auto& tc: trees_cycles) { 
                    cycles.insert(cycles.end(), tc.begin(), tc.end());
                }
            }

        };

        template<class Graph, class WeightMap, bool ParallelUsingTBB = false>
        struct ISOCyclesBuilder {

            void operator()(const Graph &g, const WeightMap &weight_map,
                    std::vector<std::shared_ptr<parmcb::SPTree<Graph, WeightMap>>> &trees,
                    std::vector<CandidateCycle<Graph, WeightMap>> &cycles) {
                typedef typename boost::property_map<Graph, boost::vertex_index_t>::type VertexIndexMapType;
                typedef typename boost::graph_traits<Graph>::vertex_iterator VertexIt;
                typedef typename boost::graph_traits<Graph>::edge_descriptor Edge;
                typedef typename boost::property_traits<WeightMap>::value_type WeightType;

                const VertexIndexMapType &index_map = boost::get(boost::vertex_index, g);

                /*
                 * Build all shortest path trees. Record which tree goes to which vertex. The tree of the i-th vertex
                 * has identifier i, also when the trees are built in parallel.
                 */
                std::vector<std::size_t> trees_index_map(boost::num_vertices(g));
                std::vector<typename boost::graph_traits<Graph>::vertex_descriptor> all_vertices;
                VertexIt ui, uiend;
                for (boost::tie(ui, uiend) = boost::vertices(g); ui != uiend; ++ui) {
                    trees_index_map[index_map[*ui]] = all_vertices.size();
                    all_vertices.push_back(*ui);
                }
                build_trees(g, weight_map, all_vertices, trees);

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

        private:

            template<bool is_tbb_enabled = ParallelUsingTBB>
            static void build_trees(const Graph &g, const WeightMap &weight_map,
                    const std::vector<typename boost::graph_traits<Graph>::vertex_descriptor> &vertices,
                    std::vector<std::shared_ptr<parmcb::SPTree<Graph, WeightMap>>> &trees,
                    typename std::enable_if<!is_tbb_enabled>::type* = 0) {
                for (std::size_t i = 0; i < vertices.size(); i++) {
                    trees.push_back(std::make_shared<parmcb::SPTree<Graph, WeightMap>>(i, g,
                            boost::get(boost::vertex_index, g), weight_map, vertices[i]));
                }
            }

            template<bool is_tbb_enabled = ParallelUsingTBB>
            static void build_trees(const Graph &g, const WeightMap &weight_map,
                    const std::vector<typename boost::graph_traits<Graph>::vertex_descriptor> &vertices,
                    std::vector<std::shared_ptr<parmcb::SPTree<Graph, WeightMap>>> &trees,
                    typename std::enable_if<is_tbb_enabled>::type* = 0) {
                const std::size_t first = trees.size();
                trees.resize(first + vertices.size());
                tbb::parallel_for(tbb::blocked_range<std::size_t>(0, vertices.size()),
                        [&](const tbb::blocked_range<std::size_t> &r) {
                            for (std::size_t i = r.begin(); i != r.end(); ++i) {
                                trees[first + i] = std::make_shared<parmcb::SPTree<Graph, WeightMap>>(i, g,
                                        boost::get(boost::vertex_index, g), weight_map, vertices[i]);
                            }
                        });
            }
        };

    } // detail

} // parmcb

#endif
