#ifndef PARMCB_SVA_SIGNED_HPP_
#define PARMCB_SVA_SIGNED_HPP_

//    Copyright (C) Dimitrios Michail 2019 - 2026.
// Distributed under the Boost Software License, Version 1.0.
//    (See accompanying file LICENSE_1_0.txt or copy at
//          https://www.boost.org/LICENSE_1_0.txt)

#include <boost/graph/graph_traits.hpp>
#include <boost/property_map/property_map.hpp>
#include <boost/tuple/detail/tuple_basic.hpp>
#include <boost/timer/timer.hpp>

#include <cstddef>
#include <cstdint>
#include <functional>
#include <iostream>
#include <iterator>
#include <limits>
#include <list>
#include <set>
#include <vector>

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

    /*
     * The algorithm, with an optional output of the certificate of optimality. The certificate of the cycle k is the
     * support vector which was used for finding it, as the list of edges which have coefficient one.
     */
    template<class Graph, class WeightMap, class CycleOutputIterator, class CertificateOutputIterator>
    typename boost::property_traits<WeightMap>::value_type mcb_sva_signed_impl(const Graph &g,
            const WeightMap &weight_map, CycleOutputIterator out, CertificateOutputIterator certificate_out) {

        typedef typename boost::graph_traits<Graph>::edge_descriptor Edge;
        typedef typename boost::graph_traits<Graph>::vertex_iterator VertexIt;
        typedef typename boost::property_traits<WeightMap>::value_type WeightType;

        PARMCB_PHASE(phase_total, PHASE_TOTAL);
        PARMCB_PHASE(phase_index, PHASE_INDEX);

        /*
         * Index the graph
         */
        ForestIndex<Graph> forest_index(g);
        auto csd = forest_index.cycle_space_dimension();

        /*
         * Initialize support vectors
         */
        std::vector<SpVecGF2<std::size_t>> support;
        for (std::size_t k = 0; k < csd; k++) {
            support.emplace_back(k);
        }

        PARMCB_PHASE_END(phase_index);
        PARMCB_PHASE(phase_setup, PHASE_SETUP);

        /*
         * Initialize updater of support vectors.
         */
        parmcb::detail::SupportVectorUpdater<std::vector<SpVecGF2<std::size_t>>, false> sva_updater(support);

        /*
         * Shortest path search, with memory which is allocated once and used by all the searches.
         */
        parmcb::detail::WeightedSignedGraph<Graph, WeightMap> search_graph(g, weight_map);
        parmcb::detail::WeightedSignedWorkspace<Graph, WeightType> search_workspace(search_graph);

        PARMCB_PHASE_END(phase_setup);

        boost::timer::cpu_timer cycle_timer;
        cycle_timer.stop();
        boost::timer::cpu_timer support_timer;
        support_timer.stop();

        /*
         * Main loop
         */
        WeightType mcb_weight = WeightType();
        for (std::size_t k = 0; k < csd; k++) {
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
            std::less<WeightType> compare = std::less<WeightType>();
            std::tuple<std::set<Edge>, WeightType, bool> best = std::make_tuple(std::set<Edge>(),
                    (std::numeric_limits<WeightType>::max)(), false);
            std::set<Edge> signed_edges;
            convert_edges(support[k], std::inserter(signed_edges, signed_edges.end()), forest_index);
            const std::vector<std::uint8_t> signed_flags = search_graph.make_flags(signed_edges);

            if (signed_edges.size() >= boost::num_vertices(g)) {
                VertexIt vi, viend;
                for (boost::tie(vi, viend) = boost::vertices(g); vi != viend; ++vi) {
                    auto v = *vi;
                    auto res = search_graph.find(search_workspace, v, true, v, false, signed_flags, nullptr,
                            std::get<2>(best), std::get<1>(best));
                    if (std::get<2>(res) && (!std::get<2>(best) || compare(std::get<1>(res), std::get<1>(best)))) {
                        best = res;
                        assert(std::get<2>(best));
                    }
                }
            } else {
                /*
                 * Heuristic in case number of signed edges is small compared to the number of vertices.
                 */
                std::vector<std::uint8_t> hidden_flags = signed_flags;
                for (auto sei = signed_edges.begin(); sei != signed_edges.end(); ++sei) {
                    auto se = *sei;
                    auto se_v = boost::source(se, g);
                    auto se_u = boost::target(se, g);
                    auto res = search_graph.find(search_workspace, se_v, true, se_u, true, signed_flags,
                            &hidden_flags, std::get<2>(best), std::get<1>(best));
                    hidden_flags[search_graph.number_of(se)] = 0;
                    if (std::get<2>(res) && std::get<0>(res).find(se) == std::get<0>(res).end()) {
                        std::get<1>(res) += boost::get(weight_map, se);
                        if (!std::get<2>(best) || compare(std::get<1>(res), std::get<1>(best))) {
                            std::get<0>(res).insert(se);
                            best = res;
                            assert(std::get<2>(best));
                        }
                    }
                }
            }
            assert(std::get<2>(best));
            cycle_timer.stop();
            PARMCB_PHASE_END(phase_search);

            /*
             * Update support vectors
             */
            support_timer.resume();
            PARMCB_PHASE(phase_update, PHASE_SUPPORT_UPDATE);
            std::set<std::size_t> cyclek;
            convert_edges(std::get<0>(best), std::inserter(cyclek, cyclek.end()), forest_index);
            sva_updater.update(k, cyclek);
            support_timer.stop();
            PARMCB_PHASE_END(phase_update);

            /*
             * Output new cycle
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
    typename boost::property_traits<WeightMap>::value_type mcb_sva_signed(const Graph &g, const WeightMap &weight_map,
            CycleOutputIterator out) {
        return detail::mcb_sva_signed_impl(g, weight_map, out, detail::NoCertificate());
    }

    /**
     * Like mcb_sva_signed(), and in addition it outputs a certificate that the basis has minimum weight. The
     * certificate is, for every cycle in the order of the output, a std::list of the edges with coefficient one in
     * the support vector which was used for finding the cycle. It is checked by check_minimum_cycle_basis() of
     * verify_minimum.hpp, which does not use any of the code of the algorithm.
     */
    template<class Graph, class WeightMap, class CycleOutputIterator, class CertificateOutputIterator>
    typename boost::property_traits<WeightMap>::value_type mcb_sva_signed_certified(const Graph &g,
            const WeightMap &weight_map, CycleOutputIterator out, CertificateOutputIterator certificate_out) {
        return detail::mcb_sva_signed_impl(g, weight_map, out, certificate_out);
    }

} // parmcb

#endif
