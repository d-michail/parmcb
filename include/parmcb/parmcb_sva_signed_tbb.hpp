#ifndef PARMCB_SVA_SIGNED_TBB_HPP_
#define PARMCB_SVA_SIGNED_TBB_HPP_

//    Copyright (C) Dimitrios Michail 2019 - 2026.
// Distributed under the Boost Software License, Version 1.0.
//    (See accompanying file LICENSE_1_0.txt or copy at
//          https://www.boost.org/LICENSE_1_0.txt)

#include <cstddef>
#include <cstdint>
#include <functional>
#include <iostream>
#include <iterator>
#include <limits>
#include <set>
#include <vector>

#include <boost/graph/graph_traits.hpp>
#include <boost/property_map/property_map.hpp>
#include <boost/tuple/detail/tuple_basic.hpp>
#include <boost/timer/timer.hpp>

#ifdef PARMCB_HAVE_TBB
#include <tbb/parallel_for.h>
#include <tbb/parallel_reduce.h>
#include <tbb/concurrent_vector.h>
#include <tbb/enumerable_thread_specific.h>
#include <tbb/task_group.h>
#endif

#include <parmcb/config.hpp>
#include <parmcb/detail/certificate.hpp>
#include <parmcb/detail/signed_dijkstra.hpp>
#include <parmcb/detail/weighted_signed_search.hpp>
#include <parmcb/detail/support_update.hpp>
#include <parmcb/forestindex.hpp>
#include <parmcb/profile.hpp>
#include <parmcb/spvecgf2.hpp>
#include <parmcb/util.hpp>

namespace parmcb {

    namespace detail {

        template<class Graph, class WeightMap>
        struct OddCycleFinder {
            typedef typename boost::graph_traits<Graph>::vertex_descriptor Vertex;
            typedef typename boost::graph_traits<Graph>::edge_descriptor Edge;
            typedef typename boost::property_traits<WeightMap>::value_type WeightType;

            typedef WeightedSignedGraph<Graph, WeightMap> SearchGraph;
            typedef typename SearchGraph::Workspace SearchWorkspace;

            OddCycleFinder(const Graph &g, const WeightMap &weight_map, const ForestIndex<Graph> &forest_index,
                    const std::vector<Vertex> &vertices) :
                    g(g), weight_map(weight_map), forest_index(forest_index), vertices(vertices), compare(
                            std::less<WeightType>()), search_graph(g, weight_map), workspaces([this]() {
                        return SearchWorkspace(search_graph);
                    }) {
            }

            std::tuple<std::set<Edge>, WeightType, bool> find(const SpVecGF2<std::size_t> &support) {
                std::set<Edge> signed_edges;
                convert_edges(support, std::inserter(signed_edges, signed_edges.end()), forest_index);
                if (signed_edges.size() == 1) {
                    return find_single_edge(*signed_edges.begin());
                } else if (signed_edges.size() >= boost::num_vertices(g)) {
                    return find_all_vertices(signed_edges);
                } else {
                    return find_less_than_vertices(signed_edges);
                }
            }

            std::tuple<std::set<Edge>, WeightType, bool> find_single_edge(const Edge &se) {
                std::tuple<std::set<Edge>, WeightType, bool> best;

                auto se_v = boost::source(se, g);
                auto se_u = boost::target(se, g);
                const std::vector<std::uint8_t> no_signed_edges(search_graph.num_edges(), 0);
                const std::vector<std::uint8_t> hidden_flags = search_graph.make_flags(std::set<Edge> { se });
                auto res = search_graph.find(workspaces.local(), se_v, true, se_u, true, no_signed_edges,
                        &hidden_flags, std::get<2>(best), std::get<1>(best));
                if (std::get<2>(res) && std::get<0>(res).find(se) == std::get<0>(res).end()) {
                    std::get<1>(res) += boost::get(weight_map, se);
                    if (!std::get<2>(best) || compare(std::get<1>(res), std::get<1>(best))) {
                        std::get<0>(res).insert(se);
                        best = res;
                    }
                }
                return best;
            }

            std::tuple<std::set<Edge>, WeightType, bool> find_all_vertices(const std::set<Edge> &signed_edges) {
                typedef std::tuple<std::set<Edge>, WeightType, bool> cycle_t;
                auto cycle_min = [&](const cycle_t &c1, const cycle_t &c2) {
                    if (!std::get<2>(c1) || !std::get<2>(c2)) {
                        if (std::get<2>(c1)) {
                            return c1;
                        } else {
                            return c2;
                        }
                    }
                    // both valid, compare
                    if (!compare(std::get<1>(c2), std::get<1>(c1))) {
                        return c1;
                    }
                    return c2;
                };

                const std::vector<std::uint8_t> signed_flags = search_graph.make_flags(signed_edges);
                return tbb::parallel_reduce(tbb::blocked_range<std::size_t>(0, boost::num_vertices(g)),
                        std::make_tuple(std::set<Edge>(), (std::numeric_limits<WeightType>::max)(), false),
                        [&](tbb::blocked_range<std::size_t> r, auto running_min) {
                            SearchWorkspace &workspace = workspaces.local();
                            for (std::size_t i = r.begin(); i < r.end(); i++) {
                                auto v = vertices[i];
                                auto res = search_graph.find(workspace, v, true, v, false, signed_flags, nullptr,
                                        std::get<2>(running_min), std::get<1>(running_min));
                                if (std::get<2>(res)
                                        && (!std::get<2>(running_min)
                                                || compare(std::get<1>(res), std::get<1>(running_min)))) {
                                    running_min = res;
                                }
                            }
                            return running_min;
                        },
                        cycle_min);

            }

            std::tuple<std::set<Edge>, WeightType, bool> find_less_than_vertices(const std::set<Edge> &signed_edges) {
                /*
                 * Heuristic in case number of signed edges is small compared to the number of vertices.
                 */
                typedef std::tuple<std::set<Edge>, WeightType, bool> cycle_t;
                auto cycle_min = [&](const cycle_t &c1, const cycle_t &c2) {
                    if (!std::get<2>(c1) || !std::get<2>(c2)) {
                        if (std::get<2>(c1)) {
                            return c1;
                        } else {
                            return c2;
                        }
                    }
                    // both valid, compare
                    if (!compare(std::get<1>(c2), std::get<1>(c1))) {
                        return c1;
                    }
                    return c2;
                };

                // The i-th signed edge, in the order of the set, is searched with the signed edges from the i-th
                // on hidden, that is the edge itself and all the ones after it.
                std::vector<Edge> signed_edges_as_vector(signed_edges.begin(), signed_edges.end());
                std::vector<std::size_t> signed_edge_numbers;
                for (const Edge &e : signed_edges_as_vector)
                    signed_edge_numbers.push_back(search_graph.number_of(e));
                const std::vector<std::uint8_t> signed_flags = search_graph.make_flags(signed_edges);
                return tbb::parallel_reduce(tbb::blocked_range<std::size_t>(0, signed_edges_as_vector.size()),
                        std::make_tuple(std::set<Edge>(), (std::numeric_limits<WeightType>::max)(), false),
                        [&](tbb::blocked_range<std::size_t> r, auto running_min) {
                            SearchWorkspace &workspace = workspaces.local();
                            std::vector<std::uint8_t> hidden_flags;
                            for (std::size_t i = r.begin(); i < r.end(); i++) {
                                auto se = signed_edges_as_vector.at(i);
                                auto se_v = boost::source(se, g);
                                auto se_u = boost::target(se, g);
                                hidden_flags = signed_flags;
                                for (std::size_t j = 0; j < i; j++)
                                    hidden_flags[signed_edge_numbers[j]] = 0;
                                auto res = search_graph.find(workspace, se_v, true, se_u, true, signed_flags,
                                        &hidden_flags, std::get<2>(running_min), std::get<1>(running_min));
                                if (std::get<2>(res) && std::get<0>(res).find(se) == std::get<0>(res).end()) {
                                    std::get<1>(res) += boost::get(weight_map, se);
                                    if (!std::get<2>(running_min)
                                            || compare(std::get<1>(res), std::get<1>(running_min))) {
                                        std::get<0>(res).insert(se);
                                        running_min = res;
                                    }
                                }
                            }
                            return running_min;
                        },
                        cycle_min);
            }

            const Graph &g;
            const WeightMap &weight_map;
            const ForestIndex<Graph> &forest_index;
            const std::vector<Vertex> &vertices;
            const std::less<WeightType> compare;
            SearchGraph search_graph;
            tbb::enumerable_thread_specific<SearchWorkspace> workspaces;
        };

    }

namespace detail {

    template<class Graph, class WeightMap, class CycleOutputIterator, class CertificateOutputIterator>
    typename boost::property_traits<WeightMap>::value_type mcb_sva_signed_tbb_impl(const Graph &g,
            const WeightMap &weight_map, CycleOutputIterator out, CertificateOutputIterator certificate_out) {

        typedef typename boost::graph_traits<Graph>::vertex_descriptor Vertex;
        typedef typename boost::graph_traits<Graph>::vertex_iterator VertexIt;
        typedef typename boost::graph_traits<Graph>::edge_descriptor Edge;
        typedef typename boost::property_traits<WeightMap>::value_type WeightType;

        PARMCB_PHASE(phase_total, PHASE_TOTAL);
        PARMCB_PHASE(phase_index, PHASE_INDEX);

        /*
         * Index the graph
         */
        ForestIndex<Graph> forest_index(g);
        auto csd = forest_index.cycle_space_dimension();
#ifdef PARMCB_LOGGING
        std::cout << "Cycle dimension " << csd << std::endl;
#endif
        std::vector<Vertex> vertices;
        {
            VertexIt vi, viend;
            for (boost::tie(vi, viend) = boost::vertices(g); vi != viend; ++vi) {
                vertices.push_back(*vi);
            }
        }

        /*
         * Initialize support vectors
         */
        tbb::concurrent_vector<SpVecGF2<std::size_t>> support;
        tbb::parallel_for(tbb::blocked_range<std::size_t>(0, csd), [&](const tbb::blocked_range<std::size_t> &r) {
            for (std::size_t i = r.begin(); i != r.end(); ++i) {
                support.push_back(SpVecGF2<std::size_t> { i });
            }
        });

        PARMCB_PHASE_END(phase_index);
        PARMCB_PHASE(phase_setup, PHASE_SETUP);

        /*
         * Initialize updater of support vectors.
         */
        parmcb::detail::SupportVectorUpdater<tbb::concurrent_vector<SpVecGF2<std::size_t>>, true> sva_updater(support);

        boost::timer::cpu_timer cycle_timer;
        cycle_timer.stop();
        boost::timer::cpu_timer support_timer;
        support_timer.stop();

        /*
         * Main loop
         */
        WeightType mcb_weight = WeightType();
        parmcb::detail::OddCycleFinder<Graph, WeightMap> odd_cycle_finder(g, weight_map, forest_index, vertices);
        PARMCB_PHASE_END(phase_setup);
        for (std::size_t k = 0; k < csd; k++) {
#ifdef PARMCB_LOGGING
            if (k % 250 == 0) {
                std::cout << "iteration = " << k << std::endl;
            }
#endif

            /*
             * Choose the sparsest support heuristic
             */
            PARMCB_PHASE(phase_heuristic, PHASE_HEURISTIC);
            sva_updater.min_support_heuristic(k);
            PARMCB_PHASE_END(phase_heuristic);

            /*
             * Compute shortest odd cycle
             */
            cycle_timer.resume();
            PARMCB_PHASE(phase_search, PHASE_SEARCH);
            auto cycle = odd_cycle_finder.find(support[k]);
            cycle_timer.stop();
            PARMCB_PHASE_END(phase_search);

            /*
             * Update support vectors
             */
            support_timer.resume();
            PARMCB_PHASE(phase_update, PHASE_SUPPORT_UPDATE);
            std::set<std::size_t> cyclek;
            convert_edges(std::get<0>(cycle), std::inserter(cyclek, cyclek.end()), forest_index);
            sva_updater.update(k, cyclek);
            support_timer.stop();
            PARMCB_PHASE_END(phase_update);

            /*
             * Report cycle
             */
            PARMCB_PHASE(phase_output, PHASE_OUTPUT);
            std::list<Edge> cyclek_edgelist;
            std::copy(std::get<0>(cycle).begin(), std::get<0>(cycle).end(), std::back_inserter(cyclek_edgelist));
            *out++ = cyclek_edgelist;
            if (certificate_enabled<CertificateOutputIterator>::value) {
                std::list<Edge> certificate_k;
                convert_edges(support[k], std::back_inserter(certificate_k), forest_index);
                *certificate_out++ = std::move(certificate_k);
            }
            mcb_weight += std::get<1>(cycle);
            PARMCB_PHASE_END(phase_output);
            PARMCB_COUNT(COUNTER_ITERATIONS, 1);
            PARMCB_ITERATION();
        }

#ifdef PARMCB_LOGGING
        std::cout << "cycle   timer" << cycle_timer.format();
        std::cout << "support timer" << support_timer.format();
#endif

        return mcb_weight;
    }

} // detail

    template<class Graph, class WeightMap, class CycleOutputIterator>
    typename boost::property_traits<WeightMap>::value_type mcb_sva_signed_tbb(const Graph &g, const WeightMap &weight_map,
            CycleOutputIterator out) {
        return detail::mcb_sva_signed_tbb_impl(g, weight_map, out, detail::NoCertificate());
    }

    /** The parallel version of mcb_sva_signed_certified(). The certificate is the same. */
    template<class Graph, class WeightMap, class CycleOutputIterator, class CertificateOutputIterator>
    typename boost::property_traits<WeightMap>::value_type mcb_sva_signed_tbb_certified(const Graph &g,
            const WeightMap &weight_map, CycleOutputIterator out, CertificateOutputIterator certificate_out) {
        return detail::mcb_sva_signed_tbb_impl(g, weight_map, out, certificate_out);
    }

} // namespace parmcb

#endif
