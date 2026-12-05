#ifndef PARMCB_DETAIL_LANDMARK_CYCLES_HPP_
#define PARMCB_DETAIL_LANDMARK_CYCLES_HPP_

//    Copyright (C) Dimitrios Michail 2019 - 2026.
// Distributed under the Boost Software License, Version 1.0.
//    (See accompanying file LICENSE_1_0.txt or copy at
//          https://www.boost.org/LICENSE_1_0.txt)

#include <boost/graph/graph_traits.hpp>
#include <boost/property_map/property_map.hpp>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <memory>
#include <random>
#include <set>
#include <vector>

#include <parmcb/config.hpp>
#include <parmcb/sptrees.hpp>

#ifdef PARMCB_HAVE_TBB
#include <tbb/blocked_range.h>
#include <tbb/parallel_for.h>
#endif

/**
 * @file
 * The collection of candidate cycles of Kavitha, Mehlhorn and Michail, "New approximation algorithms for minimum cycle
 * bases of graphs" (Algorithmica 2011), Section 4. It has the cycles of the edges with the landmark vertices, and the
 * cycles of the edges which touch the bunch of a vertex, and it contains a cycle basis of weight at most twice the
 * minimum, whatever the landmarks are. The landmarks only change the number of cycles.
 */

namespace parmcb {

namespace detail {

/**
 * The cycles C[s,e] = SP(s,u) + e + SP(v,s) of all the edges e = (u,v) for every landmark s, and the cycles C[u,e] of
 * every vertex u and every edge e which has an endpoint in bunch(u), the vertices which are closer to u than any
 * landmark. The shortest path trees of the vertices which are not landmarks are cut to the paths which the cycles use.
 *
 * The cycles of the landmarks include the ones whose two shortest paths share their first edges. They are the cycles
 * of the closed walks, which go through the last shared vertex, and the guarantee of the weight needs them, as they may
 * not be in the collection of any other vertex.
 */
template<class Graph, class WeightMap, bool ParallelUsingTBB = false>
class LandmarkCyclesBuilder {
public:
    typedef typename boost::graph_traits<Graph>::vertex_descriptor Vertex;
    typedef typename boost::graph_traits<Graph>::edge_descriptor Edge;
    typedef typename boost::property_traits<WeightMap>::value_type WeightType;
    typedef SPTree<Graph, WeightMap> Tree;

    /**
     * @param seed the seed of the choice of the landmarks
     * @param landmarks the number of landmarks, chosen uniformly at random, or zero for the sample of the paper
     */
    explicit LandmarkCyclesBuilder(std::uint64_t seed = std::random_device { }(), std::size_t landmarks = 0) :
            _seed(seed), _landmarks(landmarks) {
    }

    void operator()(const Graph &g, const WeightMap &weight_map,
            std::vector<std::shared_ptr<Tree>> &trees, std::vector<CandidateCycle<Graph, WeightMap>> &cycles) {
        const auto index_map = boost::get(boost::vertex_index, g);
        const std::size_t n = boost::num_vertices(g);
        std::vector<Vertex> vertices(n);
        {
            typename boost::graph_traits<Graph>::vertex_iterator vi, viend;
            for (boost::tie(vi, viend) = boost::vertices(g); vi != viend; ++vi) {
                vertices[index_map[*vi]] = *vi;
            }
        }
        const std::size_t first_tree = trees.size();
        trees.resize(first_tree + n);
        for_each_vertex(n, [&](std::size_t i) {
            trees[first_tree + i] = std::make_shared<Tree>(first_tree + i, g, index_map, weight_map, vertices[i]);
        });

        // the distances between the vertices
        const WeightType infinity = (std::numeric_limits<WeightType>::max)();
        auto distance = [&](std::size_t from, std::size_t to) {
            const auto &node = trees[first_tree + from]->node(vertices[to]);
            return node == nullptr ? infinity : node->weight();
        };

        std::vector<std::size_t> landmarks = choose_landmarks(n, distance, infinity);
        _landmark_set = landmarks;
        std::vector<std::uint8_t> is_landmark(n, 0);
        std::vector<WeightType> landmark_distance(n, infinity);
        for (std::size_t s : landmarks) {
            is_landmark[s] = 1;
            for (std::size_t v = 0; v < n; v++) {
                landmark_distance[v] = (std::min)(landmark_distance[v], distance(s, v));
            }
        }

        std::vector<std::vector<CandidateCycle<Graph, WeightMap>>> tree_cycles(n);
        for_each_vertex(n, [&](std::size_t u) {
            Tree &tree = *trees[first_tree + u];
            std::vector<Edge> edges;
            if (is_landmark[u]) {
                typename boost::graph_traits<Graph>::edge_iterator ei, eiend;
                for (boost::tie(ei, eiend) = boost::edges(g); ei != eiend; ++ei) {
                    edges.push_back(*ei);
                }
            } else {
                // the edges which touch the bunch of u
                std::set<Edge> touching;
                for (std::size_t x = 0; x < n; x++) {
                    if (distance(u, x) < landmark_distance[u]) {
                        typename boost::graph_traits<Graph>::out_edge_iterator oi, oiend;
                        for (boost::tie(oi, oiend) = boost::out_edges(vertices[x], g); oi != oiend; ++oi) {
                            touching.insert(*oi);
                        }
                    }
                }
                edges.assign(touching.begin(), touching.end());
            }
            std::vector<Vertex> needed;
            for (const Edge &e : edges) {
                const Vertex a = boost::source(e, g), b = boost::target(e, g);
                if (a == b) {
                    continue;
                }
                const auto &na = tree.node(a);
                const auto &nb = tree.node(b);
                if (na == nullptr || nb == nullptr) {
                    continue;
                }
                if ((na->has_pred() && na->pred() == e) || (nb->has_pred() && nb->pred() == e)) {
                    continue; // an edge of the tree
                }
                if (tree.first(a) != tree.first(b)) {
                    tree_cycles[u].emplace_back(first_tree + u, e, boost::get(weight_map, e) + na->weight() + nb->weight());
                } else if (is_landmark[u]) {
                    std::vector<Edge> source_path, target_path;
                    tree.cycle_paths(e, source_path, target_path);
                    WeightType weight = boost::get(weight_map, e);
                    for (const Edge &p : source_path) {
                        weight += boost::get(weight_map, p);
                    }
                    for (const Edge &p : target_path) {
                        weight += boost::get(weight_map, p);
                    }
                    tree_cycles[u].emplace_back(first_tree + u, e, weight, true);
                } else {
                    continue;
                }
                needed.push_back(a);
                needed.push_back(b);
            }
            tree.keep_paths_to(needed);
        });
        // the candidate cycles are in the order of the trees, also when the trees are built in parallel
        for (std::size_t u = 0; u < n; u++) {
            cycles.insert(cycles.end(), tree_cycles[u].begin(), tree_cycles[u].end());
        }
    }

    /**
     * The number of landmarks of the last call.
     */
    std::size_t landmarks() const {
        return _landmark_set.size();
    }

    /**
     * The indices of the landmark vertices of the last call, in increasing order.
     */
    const std::vector<std::size_t>& landmark_vertices() const {
        return _landmark_set;
    }

private:
    template<class F>
    static void for_each_vertex(std::size_t n, const F &f) {
        for_each_vertex_impl<ParallelUsingTBB>(n, f);
    }

#ifdef PARMCB_HAVE_TBB
    template<bool P, class F>
    static typename std::enable_if<P>::type for_each_vertex_impl(std::size_t n, const F &f) {
        tbb::parallel_for(tbb::blocked_range<std::size_t>(0, n), [&](const tbb::blocked_range<std::size_t> &r) {
            for (std::size_t i = r.begin(); i != r.end(); ++i) {
                f(i);
            }
        });
    }
#endif

    template<bool P, class F>
    static typename std::enable_if<!P>::type for_each_vertex_impl(std::size_t n, const F &f) {
        for (std::size_t i = 0; i < n; i++) {
            f(i);
        }
    }

    /*
     * The sample of Thorup and Zwick, as in Lemma 5 of the paper: vertices are added at random, and the vertices whose
     * cluster is too large are sampled again, until every cluster has at most sqrt(n) log n vertices.
     */
    template<class Distance>
    std::vector<std::size_t> choose_landmarks(std::size_t n, const Distance &distance, WeightType infinity) const {
        std::mt19937_64 rng(_seed);
        std::vector<std::size_t> landmarks;
        if (n == 0) {
            return landmarks;
        }
        if (_landmarks > 0) {
            std::vector<std::size_t> all(n);
            for (std::size_t i = 0; i < n; i++) {
                all[i] = i;
            }
            std::shuffle(all.begin(), all.end(), rng);
            all.resize((std::min)(_landmarks, n));
            std::sort(all.begin(), all.end());
            return all;
        }
        const double bound = (std::max)(2.0, std::sqrt(static_cast<double>(n)) * std::log2(static_cast<double>(n)));
        const double expected = (std::max)(1.0, 4.0 * static_cast<double>(n) / bound);
        std::vector<std::uint8_t> chosen(n, 0);
        std::vector<std::size_t> candidates(n);
        for (std::size_t i = 0; i < n; i++) {
            candidates[i] = i;
        }
        std::uniform_real_distribution<double> uniform(0.0, 1.0);
        for (int round = 0; round < 64 && !candidates.empty(); round++) {
            const double p = (std::min)(1.0, expected / static_cast<double>(candidates.size()));
            for (std::size_t v : candidates) {
                if (!chosen[v] && uniform(rng) < p) {
                    chosen[v] = 1;
                    landmarks.push_back(v);
                }
            }
            std::vector<WeightType> nearest(n, infinity);
            for (std::size_t s : landmarks) {
                for (std::size_t v = 0; v < n; v++) {
                    nearest[v] = (std::min)(nearest[v], distance(s, v));
                }
            }
            std::vector<std::size_t> cluster(n, 0);
            for (std::size_t v = 0; v < n; v++) {
                for (std::size_t w = 0; w < n; w++) {
                    if (distance(v, w) < nearest[v]) {
                        cluster[w]++;
                    }
                }
            }
            candidates.clear();
            for (std::size_t w = 0; w < n; w++) {
                if (!chosen[w] && static_cast<double>(cluster[w]) > bound) {
                    candidates.push_back(w);
                }
            }
        }
        // after too many rounds the remaining vertices become landmarks, which has no bad effect on the guarantee
        for (std::size_t v : candidates) {
            if (!chosen[v]) {
                chosen[v] = 1;
                landmarks.push_back(v);
            }
        }
        std::sort(landmarks.begin(), landmarks.end());
        return landmarks;
    }

    std::uint64_t _seed;
    std::size_t _landmarks;
    std::vector<std::size_t> _landmark_set;
};

} // detail

} // parmcb

#endif
