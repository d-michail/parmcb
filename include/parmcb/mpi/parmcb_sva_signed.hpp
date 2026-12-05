#ifndef PARMCB_MPI_SVA_SIGNED_HPP_
#define PARMCB_MPI_SVA_SIGNED_HPP_

//    Copyright (C) Dimitrios Michail 2019 - 2026.
// Distributed under the Boost Software License, Version 1.0.
//    (See accompanying file LICENSE_1_0.txt or copy at
//          https://www.boost.org/LICENSE_1_0.txt)

#include <algorithm>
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

#include <boost/mpi/environment.hpp>
#include <boost/mpi/communicator.hpp>
#include <boost/mpi/collectives.hpp>
#include <boost/mpi/timer.hpp>

#include <tbb/concurrent_vector.h>
#include <tbb/enumerable_thread_specific.h>
#include <tbb/parallel_for.h>
#include <tbb/parallel_reduce.h>

#include <parmcb/config.hpp>
#include <parmcb/detail/certificate.hpp>
#include <parmcb/detail/signed_dijkstra.hpp>
#include <parmcb/detail/weighted_signed_search.hpp>
#include <parmcb/detail/support_update.hpp>
#include <parmcb/mpi/sptrees.hpp>
#include <parmcb/forestindex.hpp>
#include <parmcb/spvecgf2.hpp>
#include <parmcb/profile.hpp>
#include <parmcb/util.hpp>

namespace parmcb {

    namespace detail {

        template<class Graph, class WeightMap>
        std::tuple<std::set<typename boost::graph_traits<Graph>::edge_descriptor>,
                typename boost::property_traits<WeightMap>::value_type, bool> find_shortest_odd_cycle_mpi(
                const Graph &g, const WeightMap &weight_map,
                const std::vector<typename boost::graph_traits<Graph>::vertex_descriptor> &allVertices,
                const ForestIndex<Graph> &forest_index,
                const std::set<typename boost::graph_traits<Graph>::edge_descriptor> &signed_edges,
                const WeightedSignedGraph<Graph, WeightMap> &search_graph,
                tbb::enumerable_thread_specific<typename WeightedSignedGraph<Graph, WeightMap>::Workspace> &workspaces,
                boost::mpi::communicator &world) {
            PARMCB_PHASE(phase_search, PHASE_SEARCH);

            typedef typename boost::graph_traits<Graph>::vertex_descriptor Vertex;
            typedef typename boost::graph_traits<Graph>::edge_descriptor Edge;
            typedef typename boost::property_traits<WeightMap>::value_type WeightType;

            std::less<WeightType> compare = std::less<WeightType>();
            std::tuple<std::set<Edge>, WeightType, bool> best = std::make_tuple(std::set<Edge> { },
                    (std::numeric_limits<WeightType>::max)(), false);
            typedef std::tuple<std::set<Edge>, WeightType, bool> cycle_t;
            auto cycle_min = [compare](const cycle_t &c1, const cycle_t &c2) {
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

            if (signed_edges.size() == 1) {
                if (world.rank() == 0) {
                    auto se = *signed_edges.begin();
                    auto se_v = boost::source(se, g);
                    auto se_u = boost::target(se, g);
                    const std::vector<std::uint8_t> no_signed_edges(search_graph.num_edges(), 0);
                    const std::vector<std::uint8_t> hidden_flags = search_graph.make_flags(signed_edges);
                    auto res = search_graph.find(workspaces.local(), se_v, true, se_u, true, no_signed_edges,
                            &hidden_flags, std::get<2>(best), std::get<1>(best));
                    if (std::get<2>(res) && std::get<0>(res).find(se) == std::get<0>(res).end()) {
                        std::get<1>(res) += boost::get(weight_map, se);
                        if (!std::get<2>(best) || compare(std::get<1>(res), std::get<1>(best))) {
                            std::get<0>(res).insert(se);
                            best = res;
                            assert(std::get<2>(best));
                        }
                    }
                }
            } else if (signed_edges.size() < boost::num_vertices(g)) {
                /*
                 * Heuristic in case number of signed edges is small compared to the number of vertices.
                 */
                // All the ranks must use the same order of the signed edges, as every rank searches a part of them, and
                // the hidden edges of a search are the ones which come after. The order of a set of edges depends on
                // the addresses of the edges, which are different in every process. The index of an edge is the same.
                std::vector<Edge> signed_edges_as_vector(signed_edges.begin(), signed_edges.end());
                std::sort(signed_edges_as_vector.begin(), signed_edges_as_vector.end(),
                        [&forest_index](const Edge &a, const Edge &b) {
                            return forest_index(a) < forest_index(b);
                        });
                // The i-th signed edge is searched with the signed edges from the i-th on hidden, that is the edge itself
                // and all the ones after it.
                std::vector<std::size_t> signed_edge_numbers;
                for (const Edge &e : signed_edges_as_vector)
                    signed_edge_numbers.push_back(search_graph.number_of(e));
                const std::vector<std::uint8_t> signed_flags = search_graph.make_flags(signed_edges);

                std::vector<Edge> local_signed_edges_as_vector;
                std::size_t total = signed_edges_as_vector.size();
                std::size_t stride = ceil((double) total / world.size());
                std::size_t istart = world.rank() * stride;
                std::size_t iend = istart + stride;
                for (std::size_t i = istart; i < iend && i < total; i++) {
                    local_signed_edges_as_vector.push_back(signed_edges_as_vector[i]);
                }

                std::tuple<std::set<Edge>, WeightType, bool> best_local_cycle = tbb::parallel_reduce(
                        tbb::blocked_range<std::size_t>(0, local_signed_edges_as_vector.size()),
                        std::make_tuple(std::set<Edge>(), (std::numeric_limits<WeightType>::max)(), false),
                        [&](tbb::blocked_range<std::size_t> r, auto running_min) {
                            auto &workspace = workspaces.local();
                            std::vector<std::uint8_t> hidden_flags;
                            for (std::size_t i = r.begin(); i < r.end(); i++) {
                                auto se = local_signed_edges_as_vector.at(i);
                                auto se_v = boost::source(se, g);
                                auto se_u = boost::target(se, g);
                                hidden_flags = signed_flags;
                                for (std::size_t j = 0; j < istart + i; j++)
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

                std::vector<typename ForestIndex<Graph>::size_type> best_local_cycle_as_indices;
                convert_edges(std::get<0>(best_local_cycle),
                        std::inserter(best_local_cycle_as_indices, best_local_cycle_as_indices.end()), forest_index);
                SerializableMinOddCycle<Graph, WeightMap> local_min_odd_cycle(best_local_cycle_as_indices,
                        std::get<1>(best_local_cycle), std::get<2>(best_local_cycle));
                SerializableMinOddCycle<Graph, WeightMap> global_min_odd_cycle;

                PARMCB_PHASE_END(phase_search);

                PARMCB_PHASE(phase_reduce, PHASE_MPI_REDUCE);

                boost::mpi::reduce(world, local_min_odd_cycle, global_min_odd_cycle,
                        SerializableMinOddCycleMinOp<Graph, WeightMap>(), 0);

                PARMCB_PHASE_END(phase_reduce);

                convert_edges(global_min_odd_cycle.edges, std::inserter(std::get<0>(best), std::get<0>(best).end()),
                        forest_index);
                std::get<1>(best) = global_min_odd_cycle.weight;
                std::get<2>(best) = global_min_odd_cycle.exists;
            } else {
                // split implicitly all vertices
                std::vector<Vertex> localVertices;
                std::size_t stride = ceil((double) allVertices.size() / world.size());
                std::size_t istart = world.rank() * stride;
                std::size_t iend = istart + stride;
                std::size_t total = allVertices.size();
                for (std::size_t i = istart; i < iend && i < total; i++) {
                    localVertices.push_back(allVertices[i]);
                }

                const std::vector<std::uint8_t> signed_flags = search_graph.make_flags(signed_edges);
                std::tuple<std::set<Edge>, WeightType, bool> best_local_cycle = tbb::parallel_reduce(
                        tbb::blocked_range<std::size_t>(0, localVertices.size()),
                        std::make_tuple(std::set<Edge>(), (std::numeric_limits<WeightType>::max)(), false),
                        [&](tbb::blocked_range<std::size_t> r, auto running_min) {
                            auto &workspace = workspaces.local();
                            for (std::size_t i = r.begin(); i < r.end(); i++) {
                                auto v = localVertices[i];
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

                std::vector<typename ForestIndex<Graph>::size_type> best_local_cycle_as_indices;
                convert_edges(std::get<0>(best_local_cycle),
                        std::inserter(best_local_cycle_as_indices, best_local_cycle_as_indices.end()), forest_index);
                SerializableMinOddCycle<Graph, WeightMap> local_min_odd_cycle(best_local_cycle_as_indices,
                        std::get<1>(best_local_cycle), std::get<2>(best_local_cycle));
                SerializableMinOddCycle<Graph, WeightMap> global_min_odd_cycle;

                PARMCB_PHASE_END(phase_search);

                PARMCB_PHASE(phase_reduce, PHASE_MPI_REDUCE);

                boost::mpi::reduce(world, local_min_odd_cycle, global_min_odd_cycle,
                        SerializableMinOddCycleMinOp<Graph, WeightMap>(), 0);

                PARMCB_PHASE_END(phase_reduce);

                convert_edges(global_min_odd_cycle.edges, std::inserter(std::get<0>(best), std::get<0>(best).end()),
                        forest_index);
                std::get<1>(best) = global_min_odd_cycle.weight;
                std::get<2>(best) = global_min_odd_cycle.exists;
            }

            return best;
        }

    } // detail

namespace detail {

    template<class Graph, class WeightMap, class CycleOutputIterator, class CertificateOutputIterator>
    typename boost::property_traits<WeightMap>::value_type mcb_sva_signed_tbb_mpi_impl(const Graph &g,
            const WeightMap &weight_map, CycleOutputIterator out, CertificateOutputIterator certificate_out,
            boost::mpi::communicator &world) {

        typedef typename boost::graph_traits<Graph>::vertex_descriptor Vertex;
        typedef typename boost::graph_traits<Graph>::vertex_iterator VertexIt;
        typedef typename boost::graph_traits<Graph>::edge_descriptor Edge;
        typedef typename boost::property_traits<WeightMap>::value_type WeightType;

        PARMCB_PHASE(phase_total, PHASE_TOTAL);
        PARMCB_PHASE(phase_index, PHASE_INDEX);
        PARMCB_INFO("mpi_rank", static_cast<std::uint64_t>(world.rank()));
        PARMCB_INFO("mpi_size", static_cast<std::uint64_t>(world.size()));

        /*
         * Index the graph
         */
        ForestIndex<Graph> forest_index(g);
        auto csd = forest_index.cycle_space_dimension();
        std::vector<Vertex> vertices;
        {
            VertexIt vi, viend;
            for (boost::tie(vi, viend) = boost::vertices(g); vi != viend; ++vi) {
                vertices.push_back(*vi);
            }
        }

        /*
         * Initialize support vectors and sva updater.
         */
        tbb::concurrent_vector<SpVecGF2<std::size_t>> support;
        parmcb::detail::SupportVectorUpdater<tbb::concurrent_vector<SpVecGF2<std::size_t>>, true> sva_updater(support);        
        tbb::parallel_for(tbb::blocked_range<std::size_t>(0, csd), [&](const tbb::blocked_range<std::size_t> &r) {
            for (std::size_t i = r.begin(); i != r.end(); ++i) {
                support.push_back(SpVecGF2<std::size_t> { i });
            }
        });

        /*
         * Shortest path search, with memory which is allocated once for every thread and used by all the searches.
         */
        PARMCB_PHASE_END(phase_index);
        PARMCB_PHASE(phase_setup, PHASE_SETUP);
        typedef parmcb::detail::WeightedSignedGraph<Graph, WeightMap> SearchGraph;
        SearchGraph search_graph(g, weight_map);
        tbb::enumerable_thread_specific<typename SearchGraph::Workspace> workspaces([&search_graph]() {
            return typename SearchGraph::Workspace(search_graph);
        });

        boost::mpi::timer total_timer;
        PARMCB_PHASE_END(phase_setup);

        /*
         * Main loop
         */
        WeightType mcb_weight = WeightType();
        for (std::size_t k = 0; k < csd; k++) {
#ifdef PARMCB_LOGGING
            if (k % 250 == 0) {
                std::cout << "Rank " << world.rank() << " at cycle " << k << std::endl;
            }
#endif

            // broadcast support vector
            if (world.rank() == 0) {
                PARMCB_PHASE(phase_heuristic, PHASE_HEURISTIC);
                sva_updater.min_support_heuristic(k);
                PARMCB_PHASE_END(phase_heuristic);
                PARMCB_PHASE(phase_broadcast, PHASE_MPI_BROADCAST);
                boost::mpi::broadcast(world, support[k], 0);
                PARMCB_PHASE_END(phase_broadcast);
            } else {
                PARMCB_PHASE(phase_broadcast, PHASE_MPI_BROADCAST);
                SpVecGF2<std::size_t> received;
                boost::mpi::broadcast(world, received, 0);
                support[k] = received;
                PARMCB_PHASE_END(phase_broadcast);
            }

            std::set<Edge> signed_edges;
            convert_edges(support[k], std::inserter(signed_edges, signed_edges.end()), forest_index);
            std::tuple<std::set<Edge>, WeightType, bool> best = parmcb::detail::find_shortest_odd_cycle_mpi(g, weight_map,
                    vertices, forest_index, signed_edges, search_graph, workspaces, world);

            if (world.rank() == 0) {
                /*
                 * Update support vectors
                 */
                PARMCB_PHASE(phase_update, PHASE_SUPPORT_UPDATE);
                std::set<std::size_t> cyclek;
                convert_edges(std::get<0>(best), std::inserter(cyclek, cyclek.end()), forest_index);
                sva_updater.update(k, cyclek);
                PARMCB_PHASE_END(phase_update);

                /*
                 * Output cycles
                 */
                PARMCB_PHASE(phase_output, PHASE_OUTPUT);
                std::list<Edge> cyclek_edgelist;
                std::copy(std::get<0>(best).begin(), std::get<0>(best).end(), std::back_inserter(cyclek_edgelist));
                *out++ = cyclek_edgelist;
                if (certificate_enabled<CertificateOutputIterator>::value) {
                    *certificate_out++ = std::list<Edge>(signed_edges.begin(), signed_edges.end());
                }
                mcb_weight += std::get<1>(best);
                PARMCB_PHASE_END(phase_output);
            }
            PARMCB_COUNT(COUNTER_ITERATIONS, 1);
            PARMCB_ITERATION();
        }

        if (world.rank() == 0) {
#ifdef PARMCB_LOGGING
            std::cout << "Total time: " << total_timer.elapsed() << " (sec)" << std::endl;
#endif
        }

        // the weight is only added at the process of rank 0, which outputs the cycles, and all the processes return it
        {
            PARMCB_PHASE(phase_weight_broadcast, PHASE_MPI_BROADCAST);
            boost::mpi::broadcast(world, mcb_weight, 0);
        }
        return mcb_weight;
    }

} // detail

    template<class Graph, class WeightMap, class CycleOutputIterator>
    typename boost::property_traits<WeightMap>::value_type mcb_sva_signed_tbb_mpi(const Graph &g, const WeightMap &weight_map,
            CycleOutputIterator out, boost::mpi::communicator &world) {
        return detail::mcb_sva_signed_tbb_mpi_impl(g, weight_map, out, detail::NoCertificate(), world);
    }

    /**
     * Like mcb_sva_signed_tbb_mpi(), with the certificate of mcb_sva_signed_certified(). Both the cycles and the
     * certificate are output only by the process with rank 0.
     */
    template<class Graph, class WeightMap, class CycleOutputIterator, class CertificateOutputIterator>
    typename boost::property_traits<WeightMap>::value_type mcb_sva_signed_tbb_certified_mpi(const Graph &g,
            const WeightMap &weight_map, CycleOutputIterator out, CertificateOutputIterator certificate_out,
            boost::mpi::communicator &world) {
        return detail::mcb_sva_signed_tbb_mpi_impl(g, weight_map, out, certificate_out, world);
    }

} // namespace parmcb

#endif
