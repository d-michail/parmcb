#ifndef PARMCB_MPI_SVA_TREES_HPP_
#define PARMCB_MPI_SVA_TREES_HPP_

//    Copyright (C) Dimitrios Michail 2019 - 2026.
// Distributed under the Boost Software License, Version 1.0.
//    (See accompanying file LICENSE_1_0.txt or copy at
//          https://www.boost.org/LICENSE_1_0.txt)

#include <boost/graph/graph_traits.hpp>
#include <boost/property_map/property_map.hpp>
#include <boost/tuple/detail/tuple_basic.hpp>

#include <boost/mpi/environment.hpp>
#include <boost/mpi/communicator.hpp>
#include <boost/mpi/collectives.hpp>
#include <boost/mpi/timer.hpp>

#include <cstddef>
#include <functional>
#include <iostream>
#include <iterator>
#include <limits>
#include <set>
#include <vector>
#include <cmath>

#include <parmcb/config.hpp>
#include <parmcb/detail/certificate.hpp>
#include <parmcb/forestindex.hpp>
#include <parmcb/spvecgf2.hpp>
#include <parmcb/detail/fvs.hpp>
#include <parmcb/detail/cycles.hpp>
#include <parmcb/detail/landmark_cycles.hpp>
#include <parmcb/detail/support_update.hpp>
#include <parmcb/profile.hpp>
#include <parmcb/util.hpp>
#include <parmcb/mpi/sptrees.hpp>

namespace parmcb {

    template<class Graph, class WeightMap, class CycleOutputIterator, class CyclesBuilder, bool ParallelUsingTBB,
            class CertificateOutputIterator = parmcb::detail::NoCertificate>
    typename boost::property_traits<WeightMap>::value_type _mcb_sva_trees_mpi(const Graph &g, const WeightMap &weight_map,
            CycleOutputIterator out, boost::mpi::communicator &world,
            CertificateOutputIterator certificate_out = CertificateOutputIterator(),
            CyclesBuilder cycles_builder = CyclesBuilder()) {

        typedef typename boost::graph_traits<Graph>::vertex_descriptor Vertex;
        typedef typename boost::graph_traits<Graph>::edge_descriptor Edge;
        typedef typename boost::property_traits<WeightMap>::value_type WeightType;

        boost::mpi::timer total_timer;
        PARMCB_PHASE(phase_total, PHASE_TOTAL);
        PARMCB_PHASE(phase_index, PHASE_INDEX);
        PARMCB_INFO("mpi_rank", static_cast<std::uint64_t>(world.rank()));
        PARMCB_INFO("mpi_size", static_cast<std::uint64_t>(world.size()));

        /*
         * Index the graph
         */
        ForestIndex<Graph> forest_index(g);
        auto csd = forest_index.cycle_space_dimension();
#ifdef PARMCB_LOGGING
        if (world.rank() == 0) {
            std::cout << "Cycle space dimension: " << csd << std::endl;
        }
#endif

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

        PARMCB_PHASE_END(phase_index);
        PARMCB_PHASE(phase_setup, PHASE_SETUP);

        /**
         * Scatter candidate cycles
         */
        std::vector<SerializableCandidateCycle<Graph>> candidate_cycles;
        if (world.rank() == 0) {
            /*
             * Compute all vertex-edge candidate pairs
             */
            std::vector<std::shared_ptr<parmcb::SPTree<Graph, WeightMap>>> trees;
            std::vector<parmcb::CandidateCycle<Graph, WeightMap>> cycles;
            cycles_builder(g, weight_map, trees, cycles);
#ifdef PARMCB_LOGGING
            std::cout << "Total candidate cycles: " << cycles.size() << std::endl;
#endif

            std::vector<SerializableCandidateCycle<Graph>> all_candidate_cycles;
            parmcb::CandidateCycleToSerializableConverter<Graph, WeightMap> converter(trees, forest_index);
            for (const auto &c : cycles) {
                all_candidate_cycles.push_back(converter(c));
            }

            /*
             * Divide them to processes
             */
            std::size_t stride = ceil((double) all_candidate_cycles.size() / world.size());
            std::vector<std::vector<SerializableCandidateCycle<Graph>>> chunks;
            for (int p = 0; p < world.size(); p++) {
                std::size_t istart = p * stride;
                std::size_t iend = istart + stride;
                std::vector<SerializableCandidateCycle<Graph>> chunk;
                std::size_t total = all_candidate_cycles.size();
                for (std::size_t i = istart; i < iend && i < total; i++) {
                    chunk.push_back(all_candidate_cycles[i]);
                }
                chunks.push_back(chunk);
            }
            PARMCB_PHASE(phase_scatter, PHASE_MPI_SCATTER);
            boost::mpi::scatter(world, chunks, candidate_cycles, 0);
            PARMCB_PHASE_END(phase_scatter);
        } else {
            PARMCB_PHASE(phase_scatter, PHASE_MPI_SCATTER);
            boost::mpi::scatter(world, std::vector<std::vector<SerializableCandidateCycle<Graph>>> { },
                    candidate_cycles, 0);
            PARMCB_PHASE_END(phase_scatter);
        }

#ifdef PARMCB_LOGGING
        std::cout << "Rank " << world.rank() << " received " << candidate_cycles.size() << " candidates" << std::endl;
#endif

        /*
         * Group local candidate cycles per vertex
         */
        std::map<Vertex, std::vector<Edge>> perVertexCandidates;
        for (SerializableCandidateCycle<Graph> t : candidate_cycles) {
            Vertex s = t.v;
            Edge e = forest_index(t.e);
            if (perVertexCandidates.find(s) == perVertexCandidates.end()) {
                perVertexCandidates.insert(std::make_pair(s, std::vector<Edge> { }));
            }
            perVertexCandidates[s].push_back(e);
        }
        // the collection of the landmarks has cycles whose two paths share their first edges, and its trees are cut
        // to the paths of their cycles, as the trees of the sequential algorithm
        const bool landmark_collection = parmcb::detail::is_landmark_builder<CyclesBuilder>::value;

        /*
         * Build trees for local candidate cycles
         */
        std::vector<std::shared_ptr<parmcb::SPTree<Graph, WeightMap>>> trees;
        std::vector<parmcb::CandidateCycle<Graph, WeightMap>> cycles;
        {
            // The trees are independent, and building them takes most of the time of this phase. They are built in
            // parallel when threads are used, and collected in the order of the vertices, so that the identifiers of
            // the trees and the order of the candidate cycles are the same as with a sequential loop.
            std::vector<std::pair<Vertex, const std::vector<Edge>*>> items;
            for (auto const &p : perVertexCandidates) {
                items.emplace_back(p.first, &p.second);
            }
            trees.resize(items.size());
            std::vector<std::vector<CandidateCycle<Graph, WeightMap>>> cycles_per_tree(items.size());
            auto build_tree = [&](std::size_t i) {
                auto tree = std::make_shared<SPTree<Graph, WeightMap>>(i, g, boost::get(boost::vertex_index, g),
                        weight_map, items[i].first);
                if (landmark_collection) {
                    cycles_per_tree[i] = (*tree).create_candidate_cycles_with_degenerate(items[i].second->begin(),
                            items[i].second->end());
                    std::vector<Vertex> needed;
                    for (const auto &c : cycles_per_tree[i]) {
                        needed.push_back(boost::source(c.edge(), g));
                        needed.push_back(boost::target(c.edge(), g));
                    }
                    (*tree).keep_paths_to(needed);
                } else {
                    cycles_per_tree[i] = (*tree).create_candidate_cycles(items[i].second->begin(),
                            items[i].second->end());
                }
                trees[i] = tree;
            };
            if (ParallelUsingTBB) {
                tbb::parallel_for(tbb::blocked_range<std::size_t>(0, items.size()),
                        [&](const tbb::blocked_range<std::size_t> &r) {
                            for (std::size_t i = r.begin(); i != r.end(); ++i)
                                build_tree(i);
                        });
            } else {
                for (std::size_t i = 0; i < items.size(); i++)
                    build_tree(i);
            }
            for (const auto &tree_cycles : cycles_per_tree) {
                cycles.insert(cycles.end(), tree_cycles.begin(), tree_cycles.end());
            }
        }
#ifdef PARMCB_LOGGING
        std::cout << "Total candidate cycles: " << cycles.size() << std::endl;
#endif
        const bool sorted_cycles = true;
        if (sorted_cycles) {
            // sort
            std::sort(cycles.begin(), cycles.end(), [](const auto &a, const auto &b) {
                return a.weight() < b.weight();
            });
        }
        ShortestOddCycleLookup<Graph, WeightMap, ParallelUsingTBB> cycle_lookup(g, weight_map, trees, cycles,
                sorted_cycles);
        PARMCB_COUNT(COUNTER_CANDIDATES, cycles.size());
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

            //std::cout << "Rank " << world.rank() << " has support = " << support[k] << std::endl;

            std::set<Edge> signed_edges;
            convert_edges(support[k], std::inserter(signed_edges, signed_edges.end()), forest_index);

            PARMCB_PHASE(phase_search, PHASE_SEARCH);
            std::tuple<std::set<Edge>, WeightType, bool> best_local_cycle = cycle_lookup(signed_edges);
            PARMCB_PHASE_END(phase_search);

            std::vector<typename ForestIndex<Graph>::size_type> best_local_cycle_as_indices;
            convert_edges(std::get<0>(best_local_cycle),
                    std::inserter(best_local_cycle_as_indices, best_local_cycle_as_indices.end()), forest_index);
            SerializableMinOddCycle<Graph, WeightMap> local_min_odd_cycle(best_local_cycle_as_indices,
                    std::get<1>(best_local_cycle), std::get<2>(best_local_cycle));
            SerializableMinOddCycle<Graph, WeightMap> global_min_odd_cycle;

            PARMCB_PHASE(phase_reduce, PHASE_MPI_REDUCE);
            boost::mpi::reduce(world, local_min_odd_cycle, global_min_odd_cycle,
                    SerializableMinOddCycleMinOp<Graph, WeightMap>(), 0);
            PARMCB_PHASE_END(phase_reduce);

            if (world.rank() == 0) {
                PARMCB_PHASE(phase_update, PHASE_SUPPORT_UPDATE);
                std::set<std::size_t> cyclek;
                for (std::size_t e : global_min_odd_cycle.edges) {
                    cyclek.insert(e);
                }
                sva_updater.update(k, cyclek);
                PARMCB_PHASE_END(phase_update);
                PARMCB_PHASE(phase_output, PHASE_OUTPUT);

                std::list<Edge> cyclek_edgelist;
                convert_edges(global_min_odd_cycle.edges, std::inserter(cyclek_edgelist, cyclek_edgelist.end()),
                        forest_index);
                mcb_weight += global_min_odd_cycle.weight;
                *out++ = cyclek_edgelist;
                if (parmcb::detail::certificate_enabled<CertificateOutputIterator>::value) {
                    *certificate_out++ = std::list<Edge>(signed_edges.begin(), signed_edges.end());
                }
                PARMCB_PHASE_END(phase_output);
            }
            PARMCB_COUNT(COUNTER_ITERATIONS, 1);
            PARMCB_ITERATION();
        }

#ifdef PARMCB_LOGGING
        if (world.rank() == 0) {
            std::cout << "Total time: " << total_timer.elapsed() << " (sec)" << std::endl;
        }
#endif

        // the weight is only added at the process of rank 0, which outputs the cycles, and all the processes return it
        {
            PARMCB_PHASE(phase_weight_broadcast, PHASE_MPI_BROADCAST);
            boost::mpi::broadcast(world, mcb_weight, 0);
        }
        return mcb_weight;

    }

    template<class Graph, class WeightMap, class CycleOutputIterator>
    typename boost::property_traits<WeightMap>::value_type mcb_sva_fvs_trees_mpi(const Graph &g, const WeightMap &weight_map,
            CycleOutputIterator out, boost::mpi::communicator &world) {
        return _mcb_sva_trees_mpi<Graph, WeightMap, CycleOutputIterator,
                parmcb::detail::FVSCyclesBuilder<Graph, WeightMap, false>, false>(g, weight_map, out, world);
    }

    template<class Graph, class WeightMap, class CycleOutputIterator>
    typename boost::property_traits<WeightMap>::value_type mcb_sva_fvs_trees_tbb_mpi(const Graph &g,
            const WeightMap &weight_map, CycleOutputIterator out, boost::mpi::communicator &world) {
        return _mcb_sva_trees_mpi<Graph, WeightMap, CycleOutputIterator,
                parmcb::detail::FVSCyclesBuilder<Graph, WeightMap, true>, true>(g, weight_map, out, world);
    }

    template<class Graph, class WeightMap, class CycleOutputIterator>
    typename boost::property_traits<WeightMap>::value_type mcb_sva_iso_trees_mpi(const Graph &g, const WeightMap &weight_map,
            CycleOutputIterator out, boost::mpi::communicator &world) {
        return _mcb_sva_trees_mpi<Graph, WeightMap, CycleOutputIterator,
                parmcb::detail::ISOCyclesBuilder<Graph, WeightMap, false>, false>(g, weight_map, out, world);
    }

    template<class Graph, class WeightMap, class CycleOutputIterator>
    typename boost::property_traits<WeightMap>::value_type mcb_sva_iso_trees_tbb_mpi(const Graph &g,
            const WeightMap &weight_map, CycleOutputIterator out, boost::mpi::communicator &world) {
        return _mcb_sva_trees_mpi<Graph, WeightMap, CycleOutputIterator,
                parmcb::detail::ISOCyclesBuilder<Graph, WeightMap, true>, true>(g, weight_map, out, world);
    }

    template<class Graph, class WeightMap, class CycleOutputIterator>
    typename boost::property_traits<WeightMap>::value_type mcb_sva_horton_trees_mpi(const Graph &g,
            const WeightMap &weight_map, CycleOutputIterator out, boost::mpi::communicator &world) {
        return _mcb_sva_trees_mpi<Graph, WeightMap, CycleOutputIterator,
                parmcb::detail::HortonCyclesBuilder<Graph, WeightMap, false>, false>(g, weight_map, out, world);
    }

    template<class Graph, class WeightMap, class CycleOutputIterator>
    typename boost::property_traits<WeightMap>::value_type mcb_sva_horton_trees_tbb_mpi(const Graph &g,
            const WeightMap &weight_map, CycleOutputIterator out, boost::mpi::communicator &world) {
        return _mcb_sva_trees_mpi<Graph, WeightMap, CycleOutputIterator,
                parmcb::detail::HortonCyclesBuilder<Graph, WeightMap, true>, true>(g, weight_map, out, world);
    }

    /**
     * The versions of the algorithms with trees with the certificate of mcb_sva_signed_certified(). The cycles and
     * the certificate are output only by the process with rank 0.
     */
    template<class Graph, class WeightMap, class CycleOutputIterator, class CertificateOutputIterator>
    typename boost::property_traits<WeightMap>::value_type mcb_sva_fvs_trees_certified_mpi(const Graph &g,
            const WeightMap &weight_map, CycleOutputIterator out, CertificateOutputIterator certificate_out,
            boost::mpi::communicator &world) {
        return _mcb_sva_trees_mpi<Graph, WeightMap, CycleOutputIterator,
                parmcb::detail::FVSCyclesBuilder<Graph, WeightMap, false>, false, CertificateOutputIterator>(g,
                weight_map, out, world, certificate_out);
    }

    template<class Graph, class WeightMap, class CycleOutputIterator, class CertificateOutputIterator>
    typename boost::property_traits<WeightMap>::value_type mcb_sva_fvs_trees_tbb_certified_mpi(const Graph &g,
            const WeightMap &weight_map, CycleOutputIterator out, CertificateOutputIterator certificate_out,
            boost::mpi::communicator &world) {
        return _mcb_sva_trees_mpi<Graph, WeightMap, CycleOutputIterator,
                parmcb::detail::FVSCyclesBuilder<Graph, WeightMap, true>, true, CertificateOutputIterator>(g,
                weight_map, out, world, certificate_out);
    }

    template<class Graph, class WeightMap, class CycleOutputIterator, class CertificateOutputIterator>
    typename boost::property_traits<WeightMap>::value_type mcb_sva_iso_trees_certified_mpi(const Graph &g,
            const WeightMap &weight_map, CycleOutputIterator out, CertificateOutputIterator certificate_out,
            boost::mpi::communicator &world) {
        return _mcb_sva_trees_mpi<Graph, WeightMap, CycleOutputIterator,
                parmcb::detail::ISOCyclesBuilder<Graph, WeightMap, false>, false, CertificateOutputIterator>(g,
                weight_map, out, world, certificate_out);
    }

    template<class Graph, class WeightMap, class CycleOutputIterator, class CertificateOutputIterator>
    typename boost::property_traits<WeightMap>::value_type mcb_sva_iso_trees_tbb_certified_mpi(const Graph &g,
            const WeightMap &weight_map, CycleOutputIterator out, CertificateOutputIterator certificate_out,
            boost::mpi::communicator &world) {
        return _mcb_sva_trees_mpi<Graph, WeightMap, CycleOutputIterator,
                parmcb::detail::ISOCyclesBuilder<Graph, WeightMap, true>, true, CertificateOutputIterator>(g,
                weight_map, out, world, certificate_out);
    }

    template<class Graph, class WeightMap, class CycleOutputIterator, class CertificateOutputIterator>
    typename boost::property_traits<WeightMap>::value_type mcb_sva_horton_trees_certified_mpi(const Graph &g,
            const WeightMap &weight_map, CycleOutputIterator out, CertificateOutputIterator certificate_out,
            boost::mpi::communicator &world) {
        return _mcb_sva_trees_mpi<Graph, WeightMap, CycleOutputIterator,
                parmcb::detail::HortonCyclesBuilder<Graph, WeightMap, false>, false, CertificateOutputIterator>(g,
                weight_map, out, world, certificate_out);
    }

    template<class Graph, class WeightMap, class CycleOutputIterator, class CertificateOutputIterator>
    typename boost::property_traits<WeightMap>::value_type mcb_sva_horton_trees_tbb_certified_mpi(const Graph &g,
            const WeightMap &weight_map, CycleOutputIterator out, CertificateOutputIterator certificate_out,
            boost::mpi::communicator &world) {
        return _mcb_sva_trees_mpi<Graph, WeightMap, CycleOutputIterator,
                parmcb::detail::HortonCyclesBuilder<Graph, WeightMap, true>, true, CertificateOutputIterator>(g,
                weight_map, out, world, certificate_out);
    }

    /**
     * MPI version of approx2_mcb_sva_landmark_trees(). All the processes call it with the same graph and the same
     * landmarks parameter. The cycles are output at the process of rank 0, and all the processes return the weight of the
     * basis, which is at most twice the minimum. The landmarks are chosen by the process of rank 0 with its seed, and
     * then the cycles of the collection are divided among the processes. The basis may differ from the one of the
     * sequential algorithm among cycles of the same weight, but not in the guarantee.
     */
    template<class Graph, class WeightMap, class CycleOutputIterator>
    typename boost::property_traits<WeightMap>::value_type approx2_mcb_sva_landmark_trees_mpi(const Graph &g,
            const WeightMap &weight_map, CycleOutputIterator out, boost::mpi::communicator &world,
            std::uint64_t seed = std::random_device { }(), std::size_t landmarks = 0) {
        return _mcb_sva_trees_mpi<Graph, WeightMap, CycleOutputIterator,
                parmcb::detail::LandmarkCyclesBuilder<Graph, WeightMap, false>, false>(g, weight_map, out, world,
                parmcb::detail::NoCertificate(),
                parmcb::detail::LandmarkCyclesBuilder<Graph, WeightMap, false>(seed, landmarks));
    }

    template<class Graph, class WeightMap, class CycleOutputIterator>
    typename boost::property_traits<WeightMap>::value_type approx2_mcb_sva_landmark_trees_tbb_mpi(const Graph &g,
            const WeightMap &weight_map, CycleOutputIterator out, boost::mpi::communicator &world,
            std::uint64_t seed = std::random_device { }(), std::size_t landmarks = 0) {
        return _mcb_sva_trees_mpi<Graph, WeightMap, CycleOutputIterator,
                parmcb::detail::LandmarkCyclesBuilder<Graph, WeightMap, true>, true>(g, weight_map, out, world,
                parmcb::detail::NoCertificate(),
                parmcb::detail::LandmarkCyclesBuilder<Graph, WeightMap, true>(seed, landmarks));
    }

} // namespace mcb

#endif
