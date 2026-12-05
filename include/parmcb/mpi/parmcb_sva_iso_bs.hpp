#ifndef PARMCB_MPI_SVA_ISO_BS_HPP_
#define PARMCB_MPI_SVA_ISO_BS_HPP_

//    Copyright (C) Dimitrios Michail 2019 - 2026.
// Distributed under the Boost Software License, Version 1.0.
//    (See accompanying file LICENSE_1_0.txt or copy at
//          https://www.boost.org/LICENSE_1_0.txt)

#include <boost/graph/graph_traits.hpp>
#include <boost/property_map/property_map.hpp>

#include <boost/mpi/collectives.hpp>
#include <boost/mpi/communicator.hpp>

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <random>
#include <set>
#include <stdexcept>
#include <vector>

#include <parmcb/config.hpp>
#include <parmcb/parmcb_sva_iso_bs.hpp>
#include <parmcb/mpi/isometric_cycles.hpp>

namespace parmcb {

namespace detail {

/**
 * The MPI version of the binary search algorithm for undirected graphs. The processes share the construction of the
 * shortest path trees and the detection of the isometric cycles, which take most of the time. The process of rank 0
 * runs the main loop, as the search of the shortest cycle is very fast, and outputs the cycles.
 */
template<class Graph, class WeightMap, class CycleOutputIterator, bool ParallelUsingTBB,
        class CertificateOutputIterator = parmcb::detail::NoCertificate>
typename boost::property_traits<WeightMap>::value_type mcb_sva_iso_bs_mpi_impl(const Graph &g,
        const WeightMap &weight_map, CycleOutputIterator out, boost::mpi::communicator &world, double error,
        std::uint64_t seed, std::size_t block_size, std::size_t combinations,
        CertificateOutputIterator certificate_out = CertificateOutputIterator()) {
    typedef typename boost::graph_traits<Graph>::vertex_descriptor Vertex;
    typedef typename boost::graph_traits<Graph>::edge_descriptor Edge;
    typedef typename boost::property_traits<WeightMap>::value_type WeightType;

    if (!(error > 0.0 && error < 1.0)) {
        throw std::invalid_argument("error probability must be in (0,1)");
    }
    // only the process of rank 0 searches the cycles, with its own seed

    PARMCB_PHASE(phase_total, PHASE_TOTAL);
    PARMCB_INFO("mpi_rank", static_cast<std::uint64_t>(world.rank()));
    PARMCB_INFO("mpi_size", static_cast<std::uint64_t>(world.size()));
    PARMCB_PHASE(phase_index, PHASE_INDEX);
    ForestIndex<Graph> forest_index(g);
    const std::size_t csd = forest_index.cycle_space_dimension();
    PARMCB_PHASE_END(phase_index);
    if (csd == 0) {
        return WeightType();
    }

    auto walks = mpi_detail::distributed_isometric_cycles<Graph, WeightMap, ParallelUsingTBB>(g, weight_map, world);

    WeightType mcb_weight = WeightType();
    if (world.rank() == 0) {
        PARMCB_PHASE(phase_setup, PHASE_SETUP);
        // the processes number the edges in the order of the edges of the graph, and send the numbers of the steps
        std::vector<Edge> edges;
        std::vector<std::uint32_t> coordinate_of_edge;
        {
            typename boost::graph_traits<Graph>::edge_iterator ei, eiend;
            for (boost::tie(ei, eiend) = boost::edges(g); ei != eiend; ++ei) {
                edges.push_back(*ei);
                const std::size_t idx = forest_index(*ei);
                coordinate_of_edge.push_back(idx < csd ? static_cast<std::uint32_t>(idx)
                        : std::numeric_limits<std::uint32_t>::max());
            }
        }

        // sort the cycles by weight, keeping the order of the detection for the same weight
        std::vector<std::size_t> order(walks.size());
        for (std::size_t j = 0; j < order.size(); j++) {
            order[j] = j;
        }
        std::stable_sort(order.begin(), order.end(), [&walks](std::size_t a, std::size_t b) {
            return walks.weights[a] < walks.weights[b];
        });

        std::vector<std::vector<std::uint32_t>> coordinates(order.size());
        std::vector<WeightType> cycle_weights(order.size());
        for (std::size_t j = 0; j < order.size(); j++) {
            const std::size_t c = order[j];
            for (std::size_t step = walks.offsets[c]; step < walks.offsets[c + 1]; step++) {
                const std::uint32_t coordinate = coordinate_of_edge[walks.edge[step]];
                if (coordinate != std::numeric_limits<std::uint32_t>::max()) {
                    coordinates[j].push_back(coordinate);
                }
            }
            std::sort(coordinates[j].begin(), coordinates[j].end());
            cycle_weights[j] = walks.weights[c];
        }
        PARMCB_COUNT(COUNTER_CANDIDATES, order.size());
        PARMCB_PHASE_END(phase_setup);

        auto expand = [&](std::size_t j, std::set<Edge> &edge_set) {
            const std::size_t c = order[j];
            for (std::size_t step = walks.offsets[c]; step < walks.offsets[c + 1]; step++) {
                edge_set.insert(edges[walks.edge[step]]);
            }
        };
        mcb_weight = iso_bs_loop<Graph, WeightType, CycleOutputIterator, ParallelUsingTBB>(forest_index, coordinates,
                cycle_weights, expand, out, error, seed, block_size, combinations, certificate_out);
    }

    PARMCB_PHASE(phase_broadcast, PHASE_MPI_BROADCAST);
    boost::mpi::broadcast(world, mcb_weight, 0);
    PARMCB_PHASE_END(phase_broadcast);
    return mcb_weight;
}

} // detail

/**
 * MPI version of mcb_sva_iso_binary_search(). All the processes call it with the same graph. The cycles are output at
 * the process of rank 0, and all the processes return the weight. The seed of the process of rank 0 is used.
 */
template<class Graph, class WeightMap, class CycleOutputIterator>
typename boost::property_traits<WeightMap>::value_type mcb_sva_iso_binary_search_mpi(const Graph &g,
        const WeightMap &weight_map, CycleOutputIterator out, boost::mpi::communicator &world, double error = 1e-6,
        std::uint64_t seed = std::random_device { }(), std::size_t block_size = 16, std::size_t combinations = 0) {
    return detail::mcb_sva_iso_bs_mpi_impl<Graph, WeightMap, CycleOutputIterator, false>(g, weight_map, out, world,
            error, seed, block_size, combinations);
}

/**
 * The same as mcb_sva_iso_binary_search_mpi(), and the certificate of the cycles is output at the process of rank 0.
 */
template<class Graph, class WeightMap, class CycleOutputIterator, class CertificateOutputIterator>
typename boost::property_traits<WeightMap>::value_type mcb_sva_iso_binary_search_certified_mpi(const Graph &g,
        const WeightMap &weight_map, CycleOutputIterator out, CertificateOutputIterator certificate_out,
        boost::mpi::communicator &world, double error = 1e-6, std::uint64_t seed = std::random_device { }(),
        std::size_t block_size = 16, std::size_t combinations = 0) {
    return detail::mcb_sva_iso_bs_mpi_impl<Graph, WeightMap, CycleOutputIterator, false, CertificateOutputIterator>(
            g, weight_map, out, world, error, seed, block_size, combinations, certificate_out);
}

#ifdef PARMCB_HAVE_TBB

/**
 * MPI version which also uses the threads of every process.
 */
template<class Graph, class WeightMap, class CycleOutputIterator>
typename boost::property_traits<WeightMap>::value_type mcb_sva_iso_binary_search_tbb_mpi(const Graph &g,
        const WeightMap &weight_map, CycleOutputIterator out, boost::mpi::communicator &world, double error = 1e-6,
        std::uint64_t seed = std::random_device { }(), std::size_t block_size = 16, std::size_t combinations = 0) {
    return detail::mcb_sva_iso_bs_mpi_impl<Graph, WeightMap, CycleOutputIterator, true>(g, weight_map, out, world,
            error, seed, block_size, combinations);
}

template<class Graph, class WeightMap, class CycleOutputIterator, class CertificateOutputIterator>
typename boost::property_traits<WeightMap>::value_type mcb_sva_iso_binary_search_tbb_certified_mpi(const Graph &g,
        const WeightMap &weight_map, CycleOutputIterator out, CertificateOutputIterator certificate_out,
        boost::mpi::communicator &world, double error = 1e-6, std::uint64_t seed = std::random_device { }(),
        std::size_t block_size = 16, std::size_t combinations = 0) {
    return detail::mcb_sva_iso_bs_mpi_impl<Graph, WeightMap, CycleOutputIterator, true, CertificateOutputIterator>(
            g, weight_map, out, world, error, seed, block_size, combinations, certificate_out);
}

#endif

} // parmcb

#endif
