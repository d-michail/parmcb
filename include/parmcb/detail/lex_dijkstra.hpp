#ifndef PARMCB_DETAIL_LEX_DIJKSTRA_HPP_
#define PARMCB_DETAIL_LEX_DIJKSTRA_HPP_

//    Copyright (C) Dimitrios Michail 2019 - 2026.
// Distributed under the Boost Software License, Version 1.0.
//    (See accompanying file LICENSE_1_0.txt or copy at
//          https://www.boost.org/LICENSE_1_0.txt)

#include <algorithm>
#include <cstdint>
#include <iostream>
#include <vector>

#include <boost/scoped_array.hpp>
#include <boost/throw_exception.hpp>
#include <boost/functional/hash.hpp>
#include <boost/property_map/property_map.hpp>
#include <boost/property_map/function_property_map.hpp>
#include <boost/graph/graph_traits.hpp>
#include <boost/graph/graph_concepts.hpp>
#include <boost/graph/adjacency_list.hpp>
#include <boost/graph/detail/d_ary_heap.hpp>

#include <parmcb/detail/dijkstra.hpp>
#include <parmcb/detail/util.hpp>
#include <parmcb/profile.hpp>

namespace parmcb {

    namespace detail {

        template<class Graph, class DistanceMap>
        struct LexDistance {
            typedef typename boost::property_traits<DistanceMap>::value_type DistanceType;

            LexDistance() :
                    distance(DistanceType()), edge_count(0), vertex_indices() {
            }

            LexDistance(DistanceType distance, std::size_t edge_count, std::set<std::size_t> vertex_indices) :
                    distance(distance), edge_count(edge_count), vertex_indices(vertex_indices) {
            }

            DistanceType distance;
            std::size_t edge_count;
            std::set<std::size_t> vertex_indices;
        };

        template<class Graph, class DistanceMap>
        struct LexDistanceCompare {
            typedef typename boost::property_traits<DistanceMap>::value_type DistanceType;

            bool operator()(const LexDistance<Graph, DistanceMap> &a, const LexDistance<Graph, DistanceMap> &b) {
                if (a.distance < b.distance) {
                    return true;
                }
                if (a.distance > b.distance) {
                    return false;
                }
                if (a.edge_count < b.edge_count) {
                    return true;
                }
                if (a.edge_count > b.edge_count) {
                    return false;
                }

                /*
                 * The last sorting criteria is the minimum vertex index which is in the non-common part
                 * of the two paths. We maintain a sorted list of the indices.
                 */
                auto it_a = a.vertex_indices.begin();
                auto it_b = b.vertex_indices.begin();

                while(true) { 
                    if (it_a == a.vertex_indices.end()) {
                        // a is a prefix of b, or both lists are the same (for example for parallel edges), and then
                        // neither is smaller. Without the second case the loop continued after the end of the lists.
                        return it_b != b.vertex_indices.end();
                    }
                    if (it_b == b.vertex_indices.end()) {
                        return false;
                    }
                    if (*it_a < *it_b) {
                        return true;
                    }
                    if (*it_a > *it_b) {
                        return false;
                    }

                    ++it_a;
                    ++it_b;
                }
                
                return false;
            }
        };

        template<class Graph, class IndexMap, class WeightMap, class DistanceMap>
        struct LexDistanceCombine {
            typedef typename boost::property_map<Graph, boost::vertex_index_t>::type VertexIndexMapType;
            typedef typename boost::graph_traits<Graph>::edge_descriptor Edge;
            typedef typename boost::property_traits<DistanceMap>::value_type DistanceType;
            typedef typename boost::property_traits<WeightMap>::value_type WeightType;

            LexDistanceCombine(const Graph &g, const IndexMap &index_map, const WeightMap &weight_map) :
                    inf((std::numeric_limits<DistanceType>::max)()), g(g), index_map(
                            index_map), weight_map(weight_map) {
            }

            LexDistance<Graph, DistanceMap> operator()(const LexDistance<Graph, DistanceMap> &a, const Edge &e) {
                const auto index_target = index_map[boost::target(e, g)];
                const auto index_source = index_map[boost::source(e, g)];

                const WeightType e_weight = boost::get(weight_map, e);
                const WeightType sum = combine(a.distance, e_weight);

                std::set<std::size_t> vertex_indices = a.vertex_indices;
                vertex_indices.insert(index_target);
                vertex_indices.insert(index_source);

                return LexDistance<Graph, DistanceMap>(sum, a.edge_count + 1, vertex_indices);
            }

            const DistanceType inf;
            const parmcb::detail::closed_plus<DistanceType> combine;
            const Graph &g;
            const VertexIndexMapType &index_map;
            const WeightMap &weight_map;
        };

    } // detail

    template<class Graph, class WeightMap, class DistanceMap, class PredecessorMap>
    void lex_dijkstra(const Graph &g, const WeightMap &weight_map,
            const typename boost::graph_traits<Graph>::vertex_descriptor &s, DistanceMap &dist_map,
            PredecessorMap &pred_map) {

        typedef typename boost::graph_traits<Graph>::vertex_descriptor Vertex;
        typedef typename boost::property_map<Graph, boost::vertex_index_t>::type VertexIndexMapType;
        typedef typename boost::graph_traits<Graph>::edge_descriptor Edge;
        typedef typename boost::property_traits<DistanceMap>::value_type DistanceType;

        typedef typename parmcb::detail::LexDistance<Graph, DistanceMap> LexDistanceType;
        typedef typename parmcb::detail::LexDistanceCompare<Graph, DistanceMap> LexDistanceCompareType;

        const VertexIndexMapType &index_map = boost::get(boost::vertex_index, g);
        std::vector<std::size_t> index_in_heap(boost::num_vertices(g));
        boost::function_property_map<parmcb::detail::VertexIndexFunctor<Graph, std::size_t>, Vertex, std::size_t&> index_in_heap_map(
                parmcb::detail::VertexIndexFunctor<Graph, std::size_t>(index_in_heap, index_map));

        std::vector<LexDistanceType> lex_dist(boost::num_vertices(g));
        boost::function_property_map<parmcb::detail::VertexIndexFunctor<Graph, LexDistanceType>, Vertex,
                LexDistanceType&> lex_dist_map(
                parmcb::detail::VertexIndexFunctor<Graph, LexDistanceType>(lex_dist, index_map));

        typedef boost::d_ary_heap_indirect<Vertex, 4,
                boost::function_property_map<parmcb::detail::VertexIndexFunctor<Graph, std::size_t>, Vertex,
                        std::size_t&>,
                boost::function_property_map<parmcb::detail::VertexIndexFunctor<Graph, LexDistanceType>, Vertex,
                        LexDistanceType&>, LexDistanceCompareType> VertexQueue;

        LexDistanceCompareType compare;
        parmcb::detail::LexDistanceCombine<Graph, VertexIndexMapType, WeightMap, DistanceMap> combine(g, index_map, weight_map);

        VertexQueue queue(lex_dist_map, index_in_heap_map, compare);

        boost::put(lex_dist_map, s, LexDistanceType(DistanceType(), 0, std::set<std::size_t>({ index_map[s] })));
        boost::put(pred_map, s, std::make_tuple(false, Edge()));
        queue.push(s);

        while (!queue.empty()) {
            Vertex u = queue.top();
            queue.pop();
            LexDistanceType d_u = boost::get(lex_dist_map, u);

            auto eiRange = boost::out_edges(u, g);
            for (auto ei = eiRange.first; ei != eiRange.second; ++ei) {
                auto e = *ei;

                auto w = boost::target(e, g);
                if (w == u) {
                    w = boost::source(e, g);
                }
                if (w == u) {
                    // self-loop
                    continue;
                }
                if (w == s) {
                    continue;
                }

                const LexDistanceType c = combine(d_u, e);
                bool visited_w = std::get<0>(boost::get(pred_map, w));
                if (!visited_w) {
                    // first time found
                    boost::put(lex_dist_map, w, c);
                    boost::put(dist_map, w, c.distance);
                    boost::put(pred_map, w, std::make_tuple(true, e));
                    queue.push(w);
                } else if (compare(c, boost::get(lex_dist_map, w))) {
                    // already reached
                    boost::put(lex_dist_map, w, c);
                    boost::put(dist_map, w, c.distance);
                    boost::put(pred_map, w, std::make_tuple(true, e));
                    queue.update(w);
                }
            }
        }
    }

    namespace detail {

        /**
         * Indexed 4-ary heap of vertex numbers, which are ordered by a comparison of the numbers. Unlike the Boost heap
         * it does not copy the labels which it compares, which can be large.
         */
        template<class Less>
        class LexHeap {
        public:
            LexHeap(std::size_t n, const Less &less) :
                    _pos(n, 0), _less(less) {
            }

            bool empty() const {
                return _data.empty();
            }

            std::size_t top() const {
                return _data[0];
            }

            void push(std::size_t v) {
                const std::size_t index = _data.size();
                _data.push_back(v);
                _pos[v] = index;
                up(index);
            }

            void pop() {
                if (_data.size() != 1) {
                    _data[0] = _data.back();
                    _pos[_data[0]] = 0;
                    _data.pop_back();
                    down();
                } else {
                    _data.pop_back();
                }
            }

            // the label of v has decreased
            void update(std::size_t v) {
                up(_pos[v]);
            }

        private:
            static const std::size_t ARITY = 4;

            void up(std::size_t index) {
                const std::size_t moved = _data[index];
                while (index != 0) {
                    const std::size_t parent = (index - 1) / ARITY;
                    if (!_less(moved, _data[parent]))
                        break;
                    _data[index] = _data[parent];
                    _pos[_data[index]] = index;
                    index = parent;
                }
                _data[index] = moved;
                _pos[moved] = index;
            }

            void down() {
                std::size_t index = 0;
                const std::size_t moved = _data[0];
                const std::size_t size = _data.size();
                for (;;) {
                    const std::size_t first_child = index * ARITY + 1;
                    if (first_child >= size)
                        break;
                    std::size_t smallest = first_child;
                    const std::size_t last = std::min(first_child + ARITY, size);
                    for (std::size_t i = first_child + 1; i < last; ++i) {
                        if (_less(_data[i], _data[smallest]))
                            smallest = i;
                    }
                    if (!_less(_data[smallest], moved))
                        break;
                    _data[index] = _data[smallest];
                    _pos[_data[index]] = index;
                    index = smallest;
                }
                _data[index] = moved;
                _pos[moved] = index;
            }

            std::vector<std::size_t> _data;
            std::vector<std::size_t> _pos;
            Less _less;
        };

    } // detail

    /**
     * Shortest paths from a source with a tie breaking: among the paths of the same weight the ones with fewer edges,
     * and among those the one whose sorted list of the indices of its vertices is the smallest in lexicographic order.
     * The predecessors give a tree, in which the subpaths of the paths are also the chosen paths.
     *
     * It computes the same distances and predecessors as lex_dijkstra() for positive weights, but it is much faster.
     * It does not build the list of the vertices of a path unless the path is chosen, or its weight and number of
     * edges are the same as the ones of the current path, and it keeps the lists in sorted vectors.
     */
    template<class Graph, class WeightMap, class DistanceMap, class PredecessorMap>
    void lex_dijkstra_fast(const Graph &g, const WeightMap &weight_map,
            const typename boost::graph_traits<Graph>::vertex_descriptor &s, DistanceMap &dist_map,
            PredecessorMap &pred_map) {

        typedef typename boost::graph_traits<Graph>::vertex_descriptor Vertex;
        typedef typename boost::graph_traits<Graph>::edge_descriptor Edge;
        typedef typename boost::property_traits<DistanceMap>::value_type DistanceType;

        PARMCB_LOCAL_COUNTERS(counters);
        PARMCB_LOCAL_COUNT(counters, COUNTER_SEARCHES, 1);
        const auto index_map = boost::get(boost::vertex_index, g);
        const std::size_t n = boost::num_vertices(g);

        // The buffers are reused by the searches of a thread, as allocating a path for every vertex is costly. The
        // paths keep their capacity.
        struct Workspace {
            std::vector<Vertex> vertex_of;
            std::vector<DistanceType> dist;
            std::vector<std::size_t> edge_count;
            std::vector<std::vector<std::uint32_t>> path_vertices;
            std::vector<std::uint8_t> reached;
            std::vector<std::uint32_t> candidate;
        };
        static thread_local Workspace workspace;
        std::vector<Vertex> &vertex_of = workspace.vertex_of;
        vertex_of.resize(n);
        {
            typename boost::graph_traits<Graph>::vertex_iterator vi, viend;
            for (boost::tie(vi, viend) = boost::vertices(g); vi != viend; ++vi)
                vertex_of[index_map[*vi]] = *vi;
        }
        const parmcb::detail::closed_plus<DistanceType> combine;

        // the label of every vertex
        std::vector<DistanceType> &dist = workspace.dist;
        std::vector<std::size_t> &edge_count = workspace.edge_count;
        std::vector<std::vector<std::uint32_t>> &path_vertices = workspace.path_vertices;
        std::vector<std::uint8_t> &reached = workspace.reached;
        dist.resize(n);
        edge_count.assign(n, 0);
        if (path_vertices.size() < n) {
            path_vertices.resize(n);
        }
        for (std::size_t i = 0; i < n; i++) {
            path_vertices[i].clear();
        }
        reached.assign(n, 0);

        auto less = [&](std::size_t a, std::size_t b) {
            if (dist[a] < dist[b])
                return true;
            if (dist[b] < dist[a])
                return false;
            if (edge_count[a] != edge_count[b])
                return edge_count[a] < edge_count[b];
            return std::lexicographical_compare(path_vertices[a].begin(), path_vertices[a].end(),
                    path_vertices[b].begin(), path_vertices[b].end());
        };
        parmcb::detail::LexHeap<decltype(less)> queue(n, less);

        // the vertices of the path to a vertex w through u, in a buffer which is reused
        std::vector<std::uint32_t> &candidate = workspace.candidate;
        auto make_candidate = [&](std::size_t u, std::size_t w) {
            candidate = path_vertices[u];
            candidate.insert(std::lower_bound(candidate.begin(), candidate.end(), static_cast<std::uint32_t>(w)),
                    static_cast<std::uint32_t>(w));
        };

        const std::size_t source_index = index_map[s];
        dist[source_index] = DistanceType();
        edge_count[source_index] = 0;
        path_vertices[source_index].push_back(static_cast<std::uint32_t>(source_index));
        reached[source_index] = 1;
        boost::put(pred_map, s, std::make_tuple(false, Edge()));
        queue.push(source_index);

        while (!queue.empty()) {
            const std::size_t u_index = queue.top();
            queue.pop();
            PARMCB_LOCAL_COUNT(counters, COUNTER_FRONTIER_SCANS, 1);

            const Vertex u = vertex_of[u_index];
            auto eiRange = boost::out_edges(u, g);
            for (auto ei = eiRange.first; ei != eiRange.second; ++ei) {
                PARMCB_LOCAL_COUNT(counters, COUNTER_ARCS_SCANNED, 1);
                auto e = *ei;
                Vertex w = boost::target(e, g);
                if (w == u) {
                    w = boost::source(e, g);
                }
                if (w == u) {
                    // self-loop
                    continue;
                }
                if (w == s) {
                    continue;
                }
                const std::size_t w_index = index_map[w];

                const DistanceType c_dist = combine(dist[u_index], boost::get(weight_map, e));
                const std::size_t c_edges = edge_count[u_index] + 1;

                if (!reached[w_index]) {
                    // first time found
                    reached[w_index] = 1;
                    dist[w_index] = c_dist;
                    edge_count[w_index] = c_edges;
                    make_candidate(u_index, w_index);
                    path_vertices[w_index].swap(candidate);
                    boost::put(dist_map, w, c_dist);
                    boost::put(pred_map, w, std::make_tuple(true, e));
                    queue.push(w_index);
                    PARMCB_LOCAL_COUNT(counters, COUNTER_QUEUE_PUSHES, 1);
                    continue;
                }

                // already reached: is the path through u better than the current path?
                bool better;
                if (c_dist < dist[w_index]) {
                    better = true;
                } else if (dist[w_index] < c_dist) {
                    better = false;
                } else if (c_edges != edge_count[w_index]) {
                    better = c_edges < edge_count[w_index];
                } else {
                    make_candidate(u_index, w_index);
                    better = std::lexicographical_compare(candidate.begin(), candidate.end(),
                            path_vertices[w_index].begin(), path_vertices[w_index].end());
                    if (better) {
                        dist[w_index] = c_dist;
                        edge_count[w_index] = c_edges;
                        path_vertices[w_index].swap(candidate);
                        boost::put(dist_map, w, c_dist);
                        boost::put(pred_map, w, std::make_tuple(true, e));
                        queue.update(w_index);
                        PARMCB_LOCAL_COUNT(counters, COUNTER_QUEUE_UPDATES, 1);
                    }
                    continue;
                }
                if (better) {
                    dist[w_index] = c_dist;
                    edge_count[w_index] = c_edges;
                    make_candidate(u_index, w_index);
                    path_vertices[w_index].swap(candidate);
                    boost::put(dist_map, w, c_dist);
                    boost::put(pred_map, w, std::make_tuple(true, e));
                    queue.update(w_index);
                        PARMCB_LOCAL_COUNT(counters, COUNTER_QUEUE_UPDATES, 1);
                }
            }
        }
    }

} // mcb

#endif
