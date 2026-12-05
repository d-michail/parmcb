#ifndef PARMCB_DETAIL_APPROX_SPANNER_HPP_
#define PARMCB_DETAIL_APPROX_SPANNER_HPP_

//    Copyright (C) Dimitrios Michail 2019 - 2026.
// Distributed under the Boost Software License, Version 1.0.
//    (See accompanying file LICENSE_1_0.txt or copy at
//          https://www.boost.org/LICENSE_1_0.txt)
#include <parmcb/config.hpp>
#include <parmcb/detail/dijkstra.hpp>
#include <parmcb/detail/bfs.hpp>
#include <parmcb/profile.hpp>

#include <functional>
#include <numeric>

#ifdef PARMCB_HAVE_TBB
#include <tbb/parallel_for.h>
#include <tbb/parallel_reduce.h>
#include <tbb/concurrent_vector.h>
#include <tbb/task_group.h>
#endif

namespace parmcb {

namespace detail {

template<class Graph, class WeightMap, bool ParallelUsingTBB>
class NonSpannerEdgesCycleBuilder {
public:
    typedef typename boost::graph_traits<Graph>::vertex_descriptor Vertex;
    typedef typename boost::graph_traits<Graph>::edge_descriptor Edge;
    typedef typename boost::property_map<Graph, boost::vertex_index_t>::type VertexIndexMapType;
    typedef typename boost::property_traits<WeightMap>::value_type WeightType;
    typedef typename boost::property_map<Graph, boost::edge_weight_t>::type EdgeWeightMapType;

    NonSpannerEdgesCycleBuilder(const Graph &g, const WeightMap &weight_map,
            const Graph &spanner, const VertexIndexMapType &spanner_index_map,
            const std::map<Edge, Edge> &edge_spanner_to_g,
            const EdgeWeightMapType &spanner_weight_map,
            const std::vector<Edge> &non_spanner_edges,
            const boost::function_property_map<
                    parmcb::detail::VertexIndexFunctor<Graph, Vertex>, Vertex,
                    Vertex&> &vertex_g_to_spanner) :
            _g(g), _weight_map(weight_map), _spanner(spanner), _spanner_index_map(
                    spanner_index_map), _edge_spanner_to_g(edge_spanner_to_g), _spanner_weight_map(
                    spanner_weight_map), _non_spanner_edges(non_spanner_edges), _vertex_g_to_spanner(
                    vertex_g_to_spanner) {
    }

    template<class CycleOutputIterator>
    WeightType operator()(CycleOutputIterator out) {
        return construct_cycles_for_non_spanner_edges(out);
    }

private:

    template<class CycleOutputIterator, bool is_tbb_enabled = ParallelUsingTBB>
    WeightType construct_cycles_for_non_spanner_edges(CycleOutputIterator out,
            typename std::enable_if<!is_tbb_enabled>::type* = 0) {
#ifdef PARMCB_LOGGING
        std::cout << "Constructing " << _non_spanner_edges.size() << " non-spanner edges cycles." << std::endl;
#endif

        WeightType total_weight = WeightType();

        for (auto it = _non_spanner_edges.begin();
                it != _non_spanner_edges.end(); it++) {
            auto e = *it;
            Vertex v = boost::source(e, _g);
            Vertex u = boost::target(e, _g);

            std::list<Edge> cycle_edgelist;
            WeightType weight = WeightType();

            if (v != u) { 
                Vertex spanner_v = _vertex_g_to_spanner[v];
                Vertex spanner_u = _vertex_g_to_spanner[u];

                // compute shortest path on spanner
                std::vector<WeightType> dist(boost::num_vertices(_spanner),
                        (std::numeric_limits<WeightType>::max)());
                boost::function_property_map<
                        parmcb::detail::VertexIndexFunctor<Graph, WeightType>,
                        Vertex, WeightType&> dist_map(
                        parmcb::detail::VertexIndexFunctor<Graph, WeightType>(dist,
                                _spanner_index_map));
                std::vector<std::tuple<bool, Edge>> pred(
                        boost::num_vertices(_spanner),
                        std::make_tuple(false, Edge()));
                boost::function_property_map<
                        parmcb::detail::VertexIndexFunctor<Graph,
                                std::tuple<bool, Edge>>, Vertex,
                        std::tuple<bool, Edge>&> pred_map(
                        parmcb::detail::VertexIndexFunctor<Graph,
                                std::tuple<bool, Edge> >(pred, _spanner_index_map));

                // run dijkstra
                parmcb::dijkstra(_spanner, _spanner_weight_map, spanner_v, dist_map,
                        pred_map);

                // form cycle
                Vertex spanner_w = spanner_u;
                while (true) {
                    auto pred_t = boost::get(pred_map, spanner_w);
                    if (!std::get<0>(pred_t)) {
                        // no predecessor
                        break;
                    }
                    Edge spanner_ae = std::get<1>(pred_t);
                    Edge ae = _edge_spanner_to_g.at(spanner_ae);
                    cycle_edgelist.push_back(ae);
                    weight += boost::get(_weight_map, ae);

                    // go to predecessor
                    auto spanner_other = boost::target(spanner_ae, _spanner);
                    if (spanner_other == spanner_w) {
                        spanner_other = boost::source(spanner_ae, _spanner);
                    }
                    if (spanner_other == spanner_w) {
                        throw new std::runtime_error("Self loops?");
                    }
                    spanner_w = spanner_other;
                }
            }

            cycle_edgelist.push_back(e);
            weight += boost::get(_weight_map, e);

            // output
            *out++ = cycle_edgelist;
            total_weight += weight;
        }

        return total_weight;
    }

    template<class CycleOutputIterator, bool is_tbb_enabled = ParallelUsingTBB>
    WeightType construct_cycles_for_non_spanner_edges(CycleOutputIterator out,
            typename std::enable_if<is_tbb_enabled>::type* = 0) {

#ifdef PARMCB_LOGGING
        std::cout << "Constructing " << _non_spanner_edges.size() << " non-spanner edges cycles with TBB!" << std::endl;
#endif

        // the cycles are put at the position of their edge, so that the output is the one of the sequential version
        std::vector<std::list<Edge>> cycles(_non_spanner_edges.size());
        std::vector<WeightType> cycles_weights(_non_spanner_edges.size());
        tbb::parallel_for(
                tbb::blocked_range < std::size_t
                        > (0, _non_spanner_edges.size()),
                [&](const tbb::blocked_range<std::size_t> &r) {
                    for (std::size_t i = r.begin(); i != r.end(); ++i) {
                        auto e = _non_spanner_edges.at(i);

                        Vertex v = boost::source(e, _g);
                        Vertex u = boost::target(e, _g);

                        std::list<Edge> cycle_edgelist;
                        WeightType weight = WeightType();

                        if (v != u) { 
                            Vertex spanner_v = _vertex_g_to_spanner[v];
                            Vertex spanner_u = _vertex_g_to_spanner[u];

                            // compute shortest path on spanner
                            std::vector<WeightType> dist(
                                    boost::num_vertices(_spanner),
                                    (std::numeric_limits<WeightType>::max)());
                            boost::function_property_map<
                                    parmcb::detail::VertexIndexFunctor<Graph,
                                            WeightType>, Vertex, WeightType&> dist_map(
                                    parmcb::detail::VertexIndexFunctor<Graph,
                                            WeightType>(dist, _spanner_index_map));
                            std::vector<std::tuple<bool, Edge>> pred(
                                    boost::num_vertices(_spanner),
                                    std::make_tuple(false, Edge()));
                            boost::function_property_map<
                                    parmcb::detail::VertexIndexFunctor<Graph,
                                            std::tuple<bool, Edge>>, Vertex,
                                    std::tuple<bool, Edge>&> pred_map(
                                    parmcb::detail::VertexIndexFunctor<Graph,
                                            std::tuple<bool, Edge> >(pred,
                                            _spanner_index_map));

                            // run dijkstra
                            parmcb::dijkstra(_spanner, _spanner_weight_map,
                                    spanner_v, dist_map, pred_map);

                            // form cycle
                            Vertex spanner_w = spanner_u;
                            while (true) {
                                auto pred_t = boost::get(pred_map, spanner_w);
                                if (!std::get<0>(pred_t)) {
                                    // no predecessor
                                    break;
                                }
                                Edge spanner_ae = std::get<1>(pred_t);
                                Edge ae = _edge_spanner_to_g.at(spanner_ae);
                                cycle_edgelist.push_back(ae);
                                weight += boost::get(_weight_map, ae);

                                // go to predecessor
                                auto spanner_other = boost::target(spanner_ae,
                                        _spanner);
                                if (spanner_other == spanner_w) {
                                    spanner_other = boost::source(spanner_ae,
                                            _spanner);
                                }
                                if (spanner_other == spanner_w) {
                                    throw new std::runtime_error("Self loops?");
                                }
                                spanner_w = spanner_other;
                            }
                        }

                        cycle_edgelist.push_back(e);
                        weight += boost::get(_weight_map, e);

                        cycles[i] = std::move(cycle_edgelist);
                        cycles_weights[i] = weight;
                    }
                });

        // the sum in the order of the edges, as the sequential version
        WeightType total_weight = WeightType();
        for (const WeightType &weight : cycles_weights) {
            total_weight += weight;
        }

        // copy cycles
        std::copy(std::make_move_iterator(cycles.begin()), std::make_move_iterator(cycles.end()), out);

        return total_weight;
    }

    const Graph &_g;
    const WeightMap &_weight_map;
    const Graph &_spanner;
    const VertexIndexMapType &_spanner_index_map;
    const std::map<Edge, Edge> &_edge_spanner_to_g;
    const EdgeWeightMapType &_spanner_weight_map;
    const std::vector<Edge> &_non_spanner_edges;
    const boost::function_property_map<
            parmcb::detail::VertexIndexFunctor<Graph, Vertex>, Vertex, Vertex&> &_vertex_g_to_spanner;

};

template<typename Graph, typename WeightMap, typename CycleOutputIterator>
using MCBAlgoType = std::function<typename boost::property_traits<WeightMap>::value_type(const Graph&, const WeightMap&, CycleOutputIterator)>;

template<class Graph, class WeightMap, class CycleOutputIterator, bool ParallelUsingTBB>
class BaseApproxSpannerAlgorithm {
public:
    typedef typename boost::graph_traits<Graph>::vertex_descriptor Vertex;
    typedef typename boost::graph_traits<Graph>::vertex_iterator VertexIt;
    typedef typename boost::property_map<Graph, boost::vertex_index_t>::type VertexIndexMapType;
    typedef typename boost::graph_traits<Graph>::edge_descriptor Edge;
    typedef typename boost::graph_traits<Graph>::edge_iterator EdgeIt;
    typedef typename std::vector<Edge>::iterator EdgeVectorIt;
    typedef typename boost::property_traits<WeightMap>::value_type WeightType;
    typedef typename boost::property_map<Graph, boost::edge_weight_t>::type EdgeWeightMapType;

    BaseApproxSpannerAlgorithm(const Graph &g, const WeightMap &weight_map, const VertexIndexMapType& index_map,
            std::size_t k, MCBAlgoType<Graph, WeightMap, CycleOutputIterator> algo) :
            _g(g), _weight_map(weight_map), _k(k), _index_map(index_map), _vertex_g_to_spanner_vec(
                    boost::num_vertices(g),
                    (std::numeric_limits<std::size_t>::max)()), _vertex_g_to_spanner(
                    parmcb::detail::VertexIndexFunctor<Graph, Vertex>(
                            _vertex_g_to_spanner_vec, _index_map)), _spanner(), _spanner_index_map(
                    boost::get(boost::vertex_index, _spanner)), _weight(
                    WeightType()), _algo(algo) {
        construct_spanner();
    }

    WeightType run(CycleOutputIterator out) {
        check_parameters();

        PARMCB_PHASE(phase_approx_total, PHASE_APPROX_TOTAL);

        // compute spanner MCB with exact algorithm
        {
            PARMCB_PHASE(phase_spanner_exact, PHASE_SPANNER_EXACT);
            _weight += run_spanner_exact(out);
        }

        // compute remaining cycles
        {
            PARMCB_PHASE(phase_spanner_extend, PHASE_SPANNER_EXTEND);
            PARMCB_COUNT(COUNTER_EXTEND_SEARCHES, _non_spanner_edges.size());
            _weight += extend(_non_spanner_edges, out);
        }

        return _weight;
    }

    /**
     * Check the parameters, which is done before anything else.
     */
    void check_parameters() const {
        if (_k < 1) {
            throw std::runtime_error(
                    "Invalid value of k < 1 for spanner construction.");
        }
#ifdef PARMCB_INVARIANTS_CHECK
        check_edge_length_preconditions();
#endif
    }

    /**
     * Compute the minimum cycle basis of the spanner with the exact algorithm, and output its cycles as cycles of
     * the graph. The exact algorithm may be a collective one, which outputs its cycles at one process only.
     *
     * @return the weight of the basis, as the exact algorithm returns it
     */
    WeightType run_spanner_exact(CycleOutputIterator out) {
        EdgeWeightMapType spanner_weight_map = get(boost::edge_weight, _spanner);
        return run_exact_algorithm_on_spanner(spanner_weight_map, out);
    }

    /**
     * The edges of the graph which are not in the spanner, in the order of the construction.
     */
    const std::vector<Edge> &non_spanner_edges() const {
        return _non_spanner_edges;
    }

    /**
     * Output the cycles of some edges which are not in the spanner, each made of the edge and a shortest path of
     * the spanner between its end points, in the order of the edges.
     *
     * @return the sum of the weights of the cycles, added in the order of the edges
     */
    template<class Output>
    WeightType extend(const std::vector<Edge> &edges, Output out) {
        EdgeWeightMapType spanner_weight_map = get(boost::edge_weight, _spanner);
        parmcb::detail::NonSpannerEdgesCycleBuilder<Graph, WeightMap,
                ParallelUsingTBB> non_spanner_edges_cycle_builder(_g,
                _weight_map, _spanner, _spanner_index_map, _edge_spanner_to_g,
                spanner_weight_map, edges, _vertex_g_to_spanner);
        return non_spanner_edges_cycle_builder(out);
    }

private:
    /*
     * The cycles which the exact algorithm computes are made of edges of the spanner, which is a different graph
     * than the original one. They are collected, translated to the edges of the original graph and
     * then output. The container is the one of the output iterator, which must insert in a container.
     */
    WeightType run_exact_algorithm_on_spanner(const EdgeWeightMapType &spanner_weight_map, CycleOutputIterator out) {
        typedef typename CycleOutputIterator::container_type Container;
        Container spanner_cycles;
        const WeightType weight = _algo(_spanner, spanner_weight_map, std::back_inserter(spanner_cycles));
        for (const auto &spanner_cycle : spanner_cycles) {
            typename Container::value_type cycle;
            for (const auto &spanner_edge : spanner_cycle) {
                cycle.push_back(_edge_spanner_to_g.at(spanner_edge));
            }
            *out++ = std::move(cycle);
        }
        return weight;
    }

    // graph
    const Graph &_g;
    const WeightMap &_weight_map;
    const std::size_t _k;
    const VertexIndexMapType &_index_map;
    std::vector<Vertex> _vertex_g_to_spanner_vec;
    const boost::function_property_map<
            parmcb::detail::VertexIndexFunctor<Graph, Vertex>, Vertex, Vertex&> _vertex_g_to_spanner;
    std::vector<Edge> _non_spanner_edges;

    // spanner
    Graph _spanner;
    VertexIndexMapType _spanner_index_map;
    std::map<Edge, Edge> _edge_spanner_to_g;

    // mcb
    WeightType _weight;

    // wrapped algo
    MCBAlgoType<Graph, WeightMap, CycleOutputIterator> _algo;    

    void construct_spanner() {
        if (boost::num_vertices(_spanner) > 0) {
            throw std::runtime_error("Target graph is not empty");
        }

        PARMCB_PHASE(phase_spanner_build, PHASE_SPANNER_BUILD);

        // sort graph edges
        std::vector<Edge> sorted_edges;
        auto eItPair = boost::edges(_g);
        std::copy(eItPair.first, eItPair.second,
                std::back_inserter(sorted_edges));
        std::sort(sorted_edges.begin(), sorted_edges.end(),
                [&](const Edge &e1, const Edge &e2) {
                    return _weight_map[e1] < _weight_map[e2];
                });

        // create vertex set of spanner
        VertexIt vi, vi_end;
        for (std::tie(vi, vi_end) = boost::vertices(_g); vi != vi_end; ++vi) {
            Vertex v = *vi;
            Vertex spanner_v = boost::add_vertex(_spanner);
            _vertex_g_to_spanner[v] = spanner_v;
        }

        // construct edge set of spanner
        EdgeVectorIt ei, ei_end;
        for (ei = sorted_edges.begin(), ei_end = sorted_edges.end();
                ei != sorted_edges.end(); ++ei) {
            Edge e = *ei;
            Vertex v = boost::source(e, _g);
            Vertex u = boost::target(e, _g);
            Vertex spanner_v = _vertex_g_to_spanner[v];
            Vertex spanner_u = _vertex_g_to_spanner[u];

            const bool different = spanner_v != spanner_u;
            if (different) {
                PARMCB_COUNT(COUNTER_HOP_CHECKS, 1);
            }
            if (different && !parmcb::is_bfs_reachable(_spanner, spanner_v, spanner_u,
                    2 * _k - 1)) {
                // add edge to spanner
                Edge spanner_e = std::get<0>(
                        boost::add_edge(spanner_v, spanner_u, _spanner));
                // the exact algorithm and the shortest paths of the spanner need the weights of the edges
                boost::put(boost::edge_weight, _spanner, spanner_e, boost::get(_weight_map, e));
                _edge_spanner_to_g[spanner_e] = e;
            } else {
                // record missing edge from spanner
                _non_spanner_edges.push_back(e);
            }
        }

        PARMCB_COUNT(COUNTER_SPANNER_EDGES, boost::num_edges(_spanner));
        PARMCB_COUNT(COUNTER_NON_SPANNER_EDGES, _non_spanner_edges.size());

#ifdef PARMCB_LOGGING
        std::cout << "Graph has " << boost::num_edges(_g) << " edges"
                << std::endl;
        std::cout << "Spanner has " << boost::num_edges(_spanner) << " edges"
                << std::endl;
#endif

    }

    void check_edge_length_preconditions() const {
        EdgeIt ei, ei_end;
        for (std::tie(ei, ei_end) = boost::edges(_g); ei != ei_end; ++ei) {
            Edge e = *ei;
            if (_weight_map[e] < WeightType()) {
                throw std::runtime_error("Invalid edge weight.");
            }
        }
    }

};

} // detail

} // parmcb

#endif
