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
                 * The candidate cycles of all the trees, numbered in the order of the trees and then of the edges
                 * of the graph. The edges of a tree are in increasing order of the edge number, which allows a binary
                 * search for the candidate cycle of a tree and an edge.
                 */
                std::vector<Edge> edges;
                std::map<Edge, std::size_t> edge_number;
                {
                    typename boost::graph_traits<Graph>::edge_iterator ei, eiend;
                    for (boost::tie(ei, eiend) = boost::edges(g); ei != eiend; ++ei) {
                        edge_number.emplace(*ei, edges.size());
                        edges.push_back(*ei);
                    }
                }
                std::vector<std::vector<std::size_t>> tree_candidates(trees.size());
                auto generate = [&](std::size_t t) {
                    parmcb::SPTree<Graph, WeightMap> &tree = *trees[t];
                    std::vector<std::size_t> &result = tree_candidates[t];
                    for (std::size_t ei = 0; ei < edges.size(); ei++) {
                        const Edge &e = edges[ei];
                        auto *v = tree.node(boost::source(e, g)).get();
                        auto *u = tree.node(boost::target(e, g)).get();
                        if (v == nullptr || u == nullptr) {
                            continue;
                        }
                        if ((v->has_pred() && v->pred() == e) || (u->has_pred() && u->pred() == e)) {
                            continue; // tree edge
                        }
                        if (tree.first(boost::source(e, g)) == tree.first(boost::target(e, g))) {
                            continue; // shortest paths start with the same vertex
                        }
                        result.push_back(ei);
                    }
                };
                generate_all(trees.size(), generate);

                std::vector<std::size_t> candidate_tree;
                std::vector<std::size_t> candidate_edge;
                std::vector<std::size_t> tree_begin(trees.size() + 1, 0);
                for (std::size_t t = 0; t < trees.size(); t++) {
                    tree_begin[t] = candidate_tree.size();
                    for (std::size_t ei : tree_candidates[t]) {
                        candidate_tree.push_back(t);
                        candidate_edge.push_back(ei);
                    }
                    std::vector<std::size_t>().swap(tree_candidates[t]);
                }
                tree_begin[trees.size()] = candidate_tree.size();
                const std::size_t count = candidate_tree.size();

                /*
                 * Link the representations of a cycle, as the components of a union-find structure. A cycle is
                 * isometric if all of the representations in its component are good.
                 */
                std::vector<std::size_t> parent(count);
                for (std::size_t i = 0; i < count; i++) {
                    parent[i] = i;
                }
                auto find = [&parent](std::size_t x) {
                    while (parent[x] != x) {
                        parent[x] = parent[parent[x]];
                        x = parent[x];
                    }
                    return x;
                };
                auto candidate_of = [&](std::size_t tree, std::size_t edge) -> std::size_t {
                    auto first = candidate_edge.begin() + tree_begin[tree];
                    auto last = candidate_edge.begin() + tree_begin[tree + 1];
                    auto it = std::lower_bound(first, last, edge);
                    if (it == last || *it != edge) {
                        return count; // not a candidate cycle
                    }
                    return static_cast<std::size_t>(it - candidate_edge.begin());
                };

                std::vector<char> bad(count, 0);
                for (std::size_t i = 0; i < count; i++) {
                    const std::size_t t = candidate_tree[i];
                    const Edge &e = edges[candidate_edge[i]];
                    parmcb::SPTree<Graph, WeightMap> &tree_x = *trees[t];
                    const auto x = tree_x.source();
                    const auto u = boost::source(e, g);
                    const auto v = boost::target(e, g);

                    std::size_t partner = count;
                    if (x == u) {
                        partner = candidate_of(trees_index_map[index_map[v]], candidate_edge[i]);
                    } else {
                        const auto xprime = tree_x.first(u);
                        const std::size_t t_xprime = trees_index_map[index_map[xprime]];
                        if (x == trees[t_xprime]->first(v)) {
                            partner = candidate_of(t_xprime, candidate_edge[i]);
                        } else {
                            const std::size_t t_v = trees_index_map[index_map[v]];
                            if (u == trees[t_v]->first(xprime)) {
                                partner = candidate_of(t_v, edge_number.at(tree_x.node(xprime)->pred()));
                            }
                        }
                    }
                    if (partner == count) {
                        bad[i] = 1;
                    } else {
                        const std::size_t a = find(i), b = find(partner);
                        if (a != b) {
                            parent[a] = b;
                        }
                    }
                }

                std::vector<char> bad_component(count, 0);
                for (std::size_t i = 0; i < count; i++) {
                    if (bad[i]) {
                        bad_component[find(i)] = 1;
                    }
                }

                std::vector<char> in_output(count, 0);
                for (std::size_t i = 0; i < count; i++) {
                    const std::size_t root = find(i);
                    if (bad_component[root] || in_output[root]) {
                        continue;
                    }
                    const std::size_t t = candidate_tree[i];
                    const Edge &e = edges[candidate_edge[i]];
                    const parmcb::SPTree<Graph, WeightMap> &tree_v = *trees[t];
                    std::shared_ptr<SPNode<Graph, WeightMap>> spnode_v = tree_v.node(boost::source(e, g));
                    std::shared_ptr<SPNode<Graph, WeightMap>> spnode_u = tree_v.node(boost::target(e, g));
                    if (spnode_v == nullptr || spnode_u == nullptr) {
                        continue;
                    }
                    WeightType cycle_weight = boost::get(weight_map, e) + spnode_v->weight() + spnode_u->weight();
                    cycles.emplace_back(t, e, cycle_weight);
                    in_output[root] = true;
                }
            }

        private:

            /**
             * Run a function for the trees 0..count-1, in parallel if TBB is used.
             */
            template<class F, bool is_tbb_enabled = ParallelUsingTBB>
            static void generate_all(std::size_t count, const F &f, typename std::enable_if<!is_tbb_enabled>::type* = 0) {
                for (std::size_t t = 0; t < count; t++) {
                    f(t);
                }
            }

            template<class F, bool is_tbb_enabled = ParallelUsingTBB>
            static void generate_all(std::size_t count, const F &f, typename std::enable_if<is_tbb_enabled>::type* = 0) {
#ifdef PARMCB_HAVE_TBB
                tbb::parallel_for(tbb::blocked_range<std::size_t>(0, count), [&f](const tbb::blocked_range<std::size_t> &r) {
                    for (std::size_t t = r.begin(); t != r.end(); ++t) {
                        f(t);
                    }
                });
#else
                for (std::size_t t = 0; t < count; t++) {
                    f(t);
                }
#endif
            }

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
