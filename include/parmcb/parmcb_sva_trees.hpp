#ifndef PARMCB_SVA_TREES_HPP_
#define PARMCB_SVA_TREES_HPP_

//    Copyright (C) Dimitrios Michail 2019 - 2026.
// Distributed under the Boost Software License, Version 1.0.
//    (See accompanying file LICENSE_1_0.txt or copy at
//          https://www.boost.org/LICENSE_1_0.txt)

#include <boost/graph/graph_traits.hpp>
#include <boost/property_map/property_map.hpp>
#include <boost/tuple/detail/tuple_basic.hpp>
#include <boost/timer/timer.hpp>

#include <cstddef>
#include <functional>
#include <iostream>
#include <iterator>
#include <limits>
#include <set>
#include <vector>

#include <parmcb/config.hpp>
#include <parmcb/detail/certificate.hpp>
#include <parmcb/profile.hpp>
#include <parmcb/forestindex.hpp>
#include <parmcb/spvecgf2.hpp>
#include <parmcb/util.hpp>
#include <parmcb/sptrees.hpp>
#include <parmcb/detail/cycles.hpp>

namespace parmcb {

    /*
     * The algorithm with the optional certificate of optimality, see mcb_sva_signed_certified(). The certificate of
     * the cycle k is the support vector which was used for finding it, as a list of edges.
     */
    template<class Graph, class WeightMap, class CycleOutputIterator, class CyclesBuilder, bool ParallelUsingTBB,
            class CertificateOutputIterator = parmcb::detail::NoCertificate>
    typename boost::property_traits<WeightMap>::value_type _mcb_sva_trees(const Graph &g, const WeightMap &weight_map,
            CycleOutputIterator out, CertificateOutputIterator certificate_out = CertificateOutputIterator(),
            CyclesBuilder cycles_builder = CyclesBuilder()) {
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
        std::cout << "Cycle space dimension: " << csd << std::endl;
#endif

        /*
         * Initialize support vectors
         */
        std::vector<SpVecGF2<std::size_t>> support;
        for (std::size_t k = 0; k < csd; k++) {
            support.emplace_back(k);
        }

        PARMCB_PHASE_END(phase_index);

        boost::timer::cpu_timer cycle_timer;
        cycle_timer.stop();
        boost::timer::cpu_timer support_timer;
        support_timer.stop();
        boost::timer::cpu_timer trees_timer;
        trees_timer.stop();

        /*
         * Initialize all shortest path trees
         */
        trees_timer.resume();
        PARMCB_PHASE(phase_setup, PHASE_SETUP);
        std::vector<std::shared_ptr<parmcb::SPTree<Graph, WeightMap>>> trees;
        std::vector<parmcb::CandidateCycle<Graph, WeightMap>> cycles;
        cycles_builder(g, weight_map, trees, cycles);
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
        trees_timer.stop();
        PARMCB_COUNT(COUNTER_CANDIDATES, cycles.size());
        PARMCB_PHASE_END(phase_setup);

        /*
         * Main loop
         */
        WeightType mcb_weight = WeightType();
        for (std::size_t k = 0; k < csd; k++) {
#ifdef PARMCB_LOGGING
            if (k % 250 == 0) {
                std::cout << k << std::endl;
            }
#endif

            /*
             * Compute shortest odd cycle
             */
            std::set<Edge> signed_edges;
            convert_edges(support[k], std::inserter(signed_edges, signed_edges.end()), forest_index);
            cycle_timer.resume();
            PARMCB_PHASE(phase_search, PHASE_SEARCH);
            std::tuple<std::set<Edge>, WeightType, bool> best = cycle_lookup(signed_edges);
            cycle_timer.stop();
            PARMCB_PHASE_END(phase_search);

            /*
             * Update support vectors
             */
            support_timer.resume();
            PARMCB_PHASE(phase_update, PHASE_SUPPORT_UPDATE);
            PARMCB_LOCAL_COUNTERS(update_counters);
            std::set<std::size_t> cyclek;
            convert_edges(std::get<0>(best), std::inserter(cyclek, cyclek.end()), forest_index);
            for (std::size_t l = k + 1; l < csd; l++) {
                if (support[l] * cyclek == 1) {
                    support[l] += support[k];
                    PARMCB_LOCAL_COUNT(update_counters, COUNTER_SUPPORT_UPDATES, 1);
                }
            }
            support_timer.stop();
            PARMCB_PHASE_END(phase_update);

            /*
             * Output new cycle
             */
            PARMCB_PHASE(phase_output, PHASE_OUTPUT);
            std::list<Edge> cyclek_edgelist;
            std::copy(std::get<0>(best).begin(), std::get<0>(best).end(), std::back_inserter(cyclek_edgelist));
            *out++ = cyclek_edgelist;
            if (parmcb::detail::certificate_enabled<CertificateOutputIterator>::value) {
                *certificate_out++ = std::list<Edge>(signed_edges.begin(), signed_edges.end());
            }
            mcb_weight += std::get<1>(best);
            PARMCB_PHASE_END(phase_output);
            PARMCB_COUNT(COUNTER_ITERATIONS, 1);
            PARMCB_ITERATION();
        }

#ifdef PARMCB_LOGGING
        std::cout << "trees   timer" << trees_timer.format();
        std::cout << "cycle   timer" << cycle_timer.format();
        std::cout << "support timer" << support_timer.format();
#endif

        return mcb_weight;
    }

    template<class Graph, class WeightMap, class CycleOutputIterator>
    typename boost::property_traits<WeightMap>::value_type mcb_sva_fvs_trees(const Graph &g, const WeightMap &weight_map,
            CycleOutputIterator out) {
        return _mcb_sva_trees<Graph, WeightMap, CycleOutputIterator, parmcb::detail::FVSCyclesBuilder<Graph, WeightMap, false>,
                false>(g, weight_map, out);
    }

    template<class Graph, class WeightMap, class CycleOutputIterator>
    typename boost::property_traits<WeightMap>::value_type mcb_sva_fvs_trees_tbb(const Graph &g, const WeightMap &weight_map,
            CycleOutputIterator out) {
        return _mcb_sva_trees<Graph, WeightMap, CycleOutputIterator, parmcb::detail::FVSCyclesBuilder<Graph, WeightMap, true>,
                true>(g, weight_map, out);
    }

    template<class Graph, class WeightMap, class CycleOutputIterator>
    typename boost::property_traits<WeightMap>::value_type mcb_sva_iso_trees(const Graph &g, const WeightMap &weight_map,
            CycleOutputIterator out) {
        return _mcb_sva_trees<Graph, WeightMap, CycleOutputIterator, parmcb::detail::ISOCyclesBuilder<Graph, WeightMap, false>,
                false>(g, weight_map, out);
    }

    template<class Graph, class WeightMap, class CycleOutputIterator>
    typename boost::property_traits<WeightMap>::value_type mcb_sva_iso_trees_tbb(const Graph &g, const WeightMap &weight_map,
            CycleOutputIterator out) {
        return _mcb_sva_trees<Graph, WeightMap, CycleOutputIterator, parmcb::detail::ISOCyclesBuilder<Graph, WeightMap, true>,
                true>(g, weight_map, out);
    }

    /**
     * Compute a minimum cycle basis using the trees of all the vertices, which is the collection of Horton. It is the
     * largest collection, with O(mn) candidate cycles, and it is mainly useful as a baseline for the smaller ones of
     * mcb_sva_fvs_trees() and mcb_sva_iso_trees(), which give the same weight.
     */
    template<class Graph, class WeightMap, class CycleOutputIterator>
    typename boost::property_traits<WeightMap>::value_type mcb_sva_horton_trees(const Graph &g, const WeightMap &weight_map,
            CycleOutputIterator out) {
        return _mcb_sva_trees<Graph, WeightMap, CycleOutputIterator, parmcb::detail::HortonCyclesBuilder<Graph, WeightMap, false>,
                false>(g, weight_map, out);
    }

    template<class Graph, class WeightMap, class CycleOutputIterator>
    typename boost::property_traits<WeightMap>::value_type mcb_sva_horton_trees_tbb(const Graph &g, const WeightMap &weight_map,
            CycleOutputIterator out) {
        return _mcb_sva_trees<Graph, WeightMap, CycleOutputIterator, parmcb::detail::HortonCyclesBuilder<Graph, WeightMap, true>,
                true>(g, weight_map, out);
    }

    /**
     * The versions of the algorithms with the trees which output a certificate that the basis has minimum weight.
     * See mcb_sva_signed_certified(), and check_minimum_cycle_basis() for checking it. The certificate is the same
     * for the sequential and the parallel version.
     */
    template<class Graph, class WeightMap, class CycleOutputIterator, class CertificateOutputIterator>
    typename boost::property_traits<WeightMap>::value_type mcb_sva_fvs_trees_certified(const Graph &g,
            const WeightMap &weight_map, CycleOutputIterator out, CertificateOutputIterator certificate_out) {
        return _mcb_sva_trees<Graph, WeightMap, CycleOutputIterator, parmcb::detail::FVSCyclesBuilder<Graph, WeightMap, false>,
                false, CertificateOutputIterator>(g, weight_map, out, certificate_out);
    }

    template<class Graph, class WeightMap, class CycleOutputIterator, class CertificateOutputIterator>
    typename boost::property_traits<WeightMap>::value_type mcb_sva_fvs_trees_tbb_certified(const Graph &g,
            const WeightMap &weight_map, CycleOutputIterator out, CertificateOutputIterator certificate_out) {
        return _mcb_sva_trees<Graph, WeightMap, CycleOutputIterator, parmcb::detail::FVSCyclesBuilder<Graph, WeightMap, true>,
                true, CertificateOutputIterator>(g, weight_map, out, certificate_out);
    }

    template<class Graph, class WeightMap, class CycleOutputIterator, class CertificateOutputIterator>
    typename boost::property_traits<WeightMap>::value_type mcb_sva_iso_trees_certified(const Graph &g,
            const WeightMap &weight_map, CycleOutputIterator out, CertificateOutputIterator certificate_out) {
        return _mcb_sva_trees<Graph, WeightMap, CycleOutputIterator, parmcb::detail::ISOCyclesBuilder<Graph, WeightMap, false>,
                false, CertificateOutputIterator>(g, weight_map, out, certificate_out);
    }

    template<class Graph, class WeightMap, class CycleOutputIterator, class CertificateOutputIterator>
    typename boost::property_traits<WeightMap>::value_type mcb_sva_iso_trees_tbb_certified(const Graph &g,
            const WeightMap &weight_map, CycleOutputIterator out, CertificateOutputIterator certificate_out) {
        return _mcb_sva_trees<Graph, WeightMap, CycleOutputIterator, parmcb::detail::ISOCyclesBuilder<Graph, WeightMap, true>,
                true, CertificateOutputIterator>(g, weight_map, out, certificate_out);
    }

    template<class Graph, class WeightMap, class CycleOutputIterator, class CertificateOutputIterator>
    typename boost::property_traits<WeightMap>::value_type mcb_sva_horton_trees_certified(const Graph &g,
            const WeightMap &weight_map, CycleOutputIterator out, CertificateOutputIterator certificate_out) {
        return _mcb_sva_trees<Graph, WeightMap, CycleOutputIterator, parmcb::detail::HortonCyclesBuilder<Graph, WeightMap, false>,
                false, CertificateOutputIterator>(g, weight_map, out, certificate_out);
    }

    template<class Graph, class WeightMap, class CycleOutputIterator, class CertificateOutputIterator>
    typename boost::property_traits<WeightMap>::value_type mcb_sva_horton_trees_tbb_certified(const Graph &g,
            const WeightMap &weight_map, CycleOutputIterator out, CertificateOutputIterator certificate_out) {
        return _mcb_sva_trees<Graph, WeightMap, CycleOutputIterator, parmcb::detail::HortonCyclesBuilder<Graph, WeightMap, true>,
                true, CertificateOutputIterator>(g, weight_map, out, certificate_out);
    }

} // namespace parmcb

#endif
