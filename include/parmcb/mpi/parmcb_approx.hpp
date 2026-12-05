#ifndef PARMCB_MPI_APPROX_HPP_
#define PARMCB_MPI_APPROX_HPP_

//    Copyright (C) Dimitrios Michail 2019 - 2026.
// Distributed under the Boost Software License, Version 1.0.
//    (See accompanying file LICENSE_1_0.txt or copy at
//          https://www.boost.org/LICENSE_1_0.txt)

#include <boost/graph/graph_traits.hpp>
#include <boost/property_map/property_map.hpp>

#include <boost/mpi/collectives.hpp>
#include <boost/mpi/communicator.hpp>
#include <boost/serialization/vector.hpp>

#include <cstddef>
#include <cstdint>
#include <list>
#include <map>
#include <random>
#include <utility>
#include <vector>

#include <parmcb/config.hpp>
#include <parmcb/detail/approx_spanner.hpp>
#include <parmcb/detail/directed_approx.hpp>
#include <parmcb/detail/directed_search.hpp>
#include <parmcb/parmcb_approx_sva_directed.hpp>
#include <parmcb/profile.hpp>
#include <parmcb/mpi/parmcb_sva_directed_iso_bs.hpp>
#include <parmcb/mpi/parmcb_sva_iso_bs.hpp>
#ifdef PARMCB_HAVE_TBB
#include <parmcb/mpi/parmcb_sva_signed.hpp>
#endif
#include <parmcb/mpi/parmcb_sva_trees.hpp>

/**
 * @file
 * MPI versions of the approximation algorithms with a spanner. All the processes call them with the same graph and
 * the same parameters, build the same spanner, and compute the minimum cycle basis of the spanner together with an
 * MPI algorithm. The cycles of the edges which are not in the spanner are divided among the processes. The cycles
 * are output at the process of rank 0, in the order of the sequential algorithms, and all the processes return the
 * weight.
 */

namespace parmcb {

namespace detail {

/**
 * The cycles of the undirected graph, with the algorithm of the MPI communicator for the spanner.
 *
 * @tparam ParallelUsingTBB use threads for the cycles of the edges which are not in the spanner
 * @param exact the exact algorithm of the spanner, which is called by all the processes
 */
template<class Graph, class WeightMap, class CycleOutputIterator, bool ParallelUsingTBB>
typename boost::property_traits<WeightMap>::value_type approx_spanner_mpi(const Graph &g, const WeightMap &weight_map,
        std::size_t k, CycleOutputIterator out, boost::mpi::communicator &world,
        MCBAlgoType<Graph, WeightMap, CycleOutputIterator> exact) {
    typedef typename boost::graph_traits<Graph>::edge_descriptor Edge;
    typedef typename boost::property_traits<WeightMap>::value_type WeightType;

    BaseApproxSpannerAlgorithm<Graph, WeightMap, CycleOutputIterator, ParallelUsingTBB> algo(g, weight_map,
            boost::get(boost::vertex_index, g), k, exact);
    algo.check_parameters();

    PARMCB_PHASE(phase_approx_total, PHASE_APPROX_TOTAL);
    PARMCB_INFO("mpi_rank", static_cast<std::uint64_t>(world.rank()));
    PARMCB_INFO("mpi_size", static_cast<std::uint64_t>(world.size()));

    /*
     * The minimum cycle basis of the spanner, which is a collective algorithm. The cycles are output at rank 0.
     */
    WeightType exact_weight = WeightType();
    {
        PARMCB_PHASE(phase_spanner_exact, PHASE_SPANNER_EXACT);
        exact_weight = algo.run_spanner_exact(out);
    }

    /*
     * The cycles of the edges which are not in the spanner. Process r does the edges r, r + size, r + 2 size, ...
     */
    const std::vector<Edge> &non_spanner = algo.non_spanner_edges();
    const std::size_t ranks = static_cast<std::size_t>(world.size());
    const std::size_t rank = static_cast<std::size_t>(world.rank());
    std::vector<Edge> mine;
    for (std::size_t i = rank; i < non_spanner.size(); i += ranks) {
        mine.push_back(non_spanner[i]);
    }
    std::vector<std::list<Edge>> local_cycles;
    {
        PARMCB_PHASE(phase_spanner_extend, PHASE_SPANNER_EXTEND);
        PARMCB_COUNT(COUNTER_EXTEND_SEARCHES, mine.size());
        algo.extend(mine, std::back_inserter(local_cycles));
    }

    /*
     * The edges are sent as numbers, in the order of the edges of the graph.
     */
    std::vector<Edge> edges;
    std::map<Edge, std::uint32_t> number_of;
    {
        typename boost::graph_traits<Graph>::edge_iterator ei, eiend;
        for (boost::tie(ei, eiend) = boost::edges(g); ei != eiend; ++ei) {
            number_of.emplace(*ei, static_cast<std::uint32_t>(edges.size()));
            edges.push_back(*ei);
        }
    }
    std::vector<std::uint32_t> local_lengths, local_numbers;
    for (const auto &cycle : local_cycles) {
        local_lengths.push_back(static_cast<std::uint32_t>(cycle.size()));
        for (const Edge &e : cycle) {
            local_numbers.push_back(number_of.at(e));
        }
    }
    std::vector<std::vector<std::uint32_t>> all_lengths, all_numbers;
    {
        PARMCB_PHASE(phase_reduce, PHASE_MPI_REDUCE);
        boost::mpi::gather(world, local_lengths, all_lengths, 0);
        boost::mpi::gather(world, local_numbers, all_numbers, 0);
    }

    WeightType total = WeightType();
    if (world.rank() == 0) {
        // the cycle j of process r is the cycle r + j * size, and the weights are added in the order of the cycles
        std::vector<std::size_t> next_cycle(ranks, 0), next_number(ranks, 0);
        WeightType extension_weight = WeightType();
        for (std::size_t i = 0; i < non_spanner.size(); i++) {
            const std::size_t r = i % ranks;
            const std::size_t length = all_lengths[r][next_cycle[r]++];
            std::list<Edge> cycle;
            WeightType weight = WeightType();
            for (std::size_t s = 0; s < length; s++) {
                const Edge &e = edges[all_numbers[r][next_number[r]++]];
                cycle.push_back(e);
                weight += boost::get(weight_map, e);
            }
            *out++ = std::move(cycle);
            extension_weight += weight;
        }
        // as the sequential algorithm: the weight of the spanner, and then the weight of the other cycles
        total += exact_weight;
        total += extension_weight;
    }
    {
        PARMCB_PHASE(phase_broadcast, PHASE_MPI_BROADCAST);
        boost::mpi::broadcast(world, total, 0);
    }
    return total;
}

/**
 * The cycles of the directed graph, with the algorithm of the MPI communicator for the spanner.
 *
 * @param exact the exact algorithm of the spanner, which is called by all the processes
 */
template<class Graph, class WeightMap, class CycleOutputIterator, bool Parallel, class Exact>
typename boost::property_traits<WeightMap>::value_type approx_directed_spanner_mpi(const Graph &g,
        const WeightMap &weight_map, std::size_t k, CycleOutputIterator out, boost::mpi::communicator &world,
        const Exact &exact) {
    typedef typename boost::graph_traits<Graph>::edge_descriptor Edge;
    typedef typename boost::property_traits<WeightMap>::value_type W;

    DirectedApproxSpannerAlgorithm<Graph, WeightMap, Parallel> algo(g, weight_map, k);

    PARMCB_PHASE(phase_approx_total, PHASE_APPROX_TOTAL);
    PARMCB_INFO("mpi_rank", static_cast<std::uint64_t>(world.rank()));
    PARMCB_INFO("mpi_size", static_cast<std::uint64_t>(world.size()));

    // the spanner is the same for all the processes, so they all call the collective algorithm or none does
    W exact_weight = W();
    if (algo.spanner_has_cycles()) {
        PARMCB_PHASE(phase_spanner_exact, PHASE_SPANNER_EXACT);
        exact_weight = algo.run_spanner_exact(exact, out);
    }

    const std::size_t ranks = static_cast<std::size_t>(world.size());
    const std::size_t rank = static_cast<std::size_t>(world.rank());
    const std::size_t total_cycles = algo.non_spanner_edges();
    std::vector<std::size_t> mine;
    for (std::size_t i = rank; i < total_cycles; i += ranks) {
        mine.push_back(i);
    }
    std::vector<std::vector<std::pair<std::uint32_t, int>>> local_cycles(mine.size());
    std::vector<W> local_weights(mine.size());
    {
        PARMCB_PHASE(phase_spanner_extend, PHASE_SPANNER_EXTEND);
        PARMCB_COUNT(COUNTER_EXTEND_SEARCHES, mine.size());
        for_each_index<Parallel>(0, mine.size(), [&](std::size_t j) {
            local_weights[j] = algo.non_spanner_cycle(mine[j], local_cycles[j]);
        });
    }

    std::vector<std::uint32_t> local_lengths, local_numbers;
    std::vector<int> local_signs;
    for (const auto &cycle : local_cycles) {
        local_lengths.push_back(static_cast<std::uint32_t>(cycle.size()));
        for (const auto &entry : cycle) {
            local_numbers.push_back(entry.first);
            local_signs.push_back(entry.second);
        }
    }
    std::vector<std::vector<std::uint32_t>> all_lengths, all_numbers;
    std::vector<std::vector<int>> all_signs;
    std::vector<std::vector<W>> all_weights;
    {
        PARMCB_PHASE(phase_reduce, PHASE_MPI_REDUCE);
        boost::mpi::gather(world, local_lengths, all_lengths, 0);
        boost::mpi::gather(world, local_numbers, all_numbers, 0);
        boost::mpi::gather(world, local_signs, all_signs, 0);
        boost::mpi::gather(world, local_weights, all_weights, 0);
    }

    W total = W();
    if (world.rank() == 0) {
        // as the sequential algorithm: the weight of the spanner, and then the weights of the other cycles in order
        total += exact_weight;
        std::vector<std::size_t> next_cycle(ranks, 0), next_number(ranks, 0);
        for (std::size_t i = 0; i < total_cycles; i++) {
            const std::size_t r = i % ranks;
            const std::size_t j = next_cycle[r]++;
            std::list<std::pair<Edge, int>> cycle;
            for (std::size_t s = 0; s < all_lengths[r][j]; s++, next_number[r]++) {
                cycle.emplace_back(algo.edge(all_numbers[r][next_number[r]]), all_signs[r][next_number[r]]);
            }
            *out++ = std::move(cycle);
            total += all_weights[r][j];
        }
    }
    {
        PARMCB_PHASE(phase_broadcast, PHASE_MPI_BROADCAST);
        boost::mpi::broadcast(world, total, 0);
    }
    return total;
}

} // detail

/**
 * MPI versions of the approximation algorithms: the minimum cycle basis of the spanner is computed with the exact MPI
 * algorithm which has the name in it, and the cycles of the edges which are not in the spanner are divided among the
 * processes. The functions with tbb in the name use threads in the processes.
 *
 * All the processes call them with the same graph and parameters, the cycles are output at the process of rank 0,
 * and all the processes return the weight, which is the one of the sequential algorithm.
 */
#ifdef PARMCB_HAVE_TBB
template<class Graph, class WeightMap, class CycleOutputIterator>
typename boost::property_traits<WeightMap>::value_type approx_mcb_sva_signed_tbb_mpi(const Graph &g,
        const WeightMap &weight, std::size_t k, CycleOutputIterator out, boost::mpi::communicator &world) {
    auto exact = [&world](const Graph &spanner, const WeightMap &spanner_weight, CycleOutputIterator spanner_out) {
        return mcb_sva_signed_tbb_mpi(spanner, spanner_weight, spanner_out, world);
    };
    return detail::approx_spanner_mpi<Graph, WeightMap, CycleOutputIterator, true>(g, weight, k, out, world, exact);
}

#endif

template<class Graph, class WeightMap, class CycleOutputIterator>
typename boost::property_traits<WeightMap>::value_type approx_mcb_sva_fvs_trees_mpi(const Graph &g,
        const WeightMap &weight, std::size_t k, CycleOutputIterator out, boost::mpi::communicator &world) {
    auto exact = [&world](const Graph &spanner, const WeightMap &spanner_weight, CycleOutputIterator spanner_out) {
        return mcb_sva_fvs_trees_mpi(spanner, spanner_weight, spanner_out, world);
    };
    return detail::approx_spanner_mpi<Graph, WeightMap, CycleOutputIterator, false>(g, weight, k, out, world, exact);
}

template<class Graph, class WeightMap, class CycleOutputIterator>
typename boost::property_traits<WeightMap>::value_type approx_mcb_sva_fvs_trees_tbb_mpi(const Graph &g,
        const WeightMap &weight, std::size_t k, CycleOutputIterator out, boost::mpi::communicator &world) {
    auto exact = [&world](const Graph &spanner, const WeightMap &spanner_weight, CycleOutputIterator spanner_out) {
        return mcb_sva_fvs_trees_tbb_mpi(spanner, spanner_weight, spanner_out, world);
    };
    return detail::approx_spanner_mpi<Graph, WeightMap, CycleOutputIterator, true>(g, weight, k, out, world, exact);
}

template<class Graph, class WeightMap, class CycleOutputIterator>
typename boost::property_traits<WeightMap>::value_type approx_mcb_sva_iso_trees_mpi(const Graph &g,
        const WeightMap &weight, std::size_t k, CycleOutputIterator out, boost::mpi::communicator &world) {
    auto exact = [&world](const Graph &spanner, const WeightMap &spanner_weight, CycleOutputIterator spanner_out) {
        return mcb_sva_iso_trees_mpi(spanner, spanner_weight, spanner_out, world);
    };
    return detail::approx_spanner_mpi<Graph, WeightMap, CycleOutputIterator, false>(g, weight, k, out, world, exact);
}

template<class Graph, class WeightMap, class CycleOutputIterator>
typename boost::property_traits<WeightMap>::value_type approx_mcb_sva_iso_trees_tbb_mpi(const Graph &g,
        const WeightMap &weight, std::size_t k, CycleOutputIterator out, boost::mpi::communicator &world) {
    auto exact = [&world](const Graph &spanner, const WeightMap &spanner_weight, CycleOutputIterator spanner_out) {
        return mcb_sva_iso_trees_tbb_mpi(spanner, spanner_weight, spanner_out, world);
    };
    return detail::approx_spanner_mpi<Graph, WeightMap, CycleOutputIterator, true>(g, weight, k, out, world, exact);
}

/**
 * The exact algorithm of the spanner is the binary search over the isometric cycles. The processes use the seed of
 * the process of rank 0, and the result is the same as the one of approx_mcb_sva_iso_binary_search() with that seed.
 */
template<class Graph, class WeightMap, class CycleOutputIterator>
typename boost::property_traits<WeightMap>::value_type approx_mcb_sva_iso_binary_search_mpi(const Graph &g,
        const WeightMap &weight, std::size_t k, CycleOutputIterator out, boost::mpi::communicator &world,
        double error = 1e-6, std::uint64_t seed = std::random_device { }(), std::size_t block_size = 16,
        std::size_t combinations = 0) {
    detail::check_approx_error(error);
    auto exact = [&](const Graph &spanner, const WeightMap &spanner_weight, CycleOutputIterator spanner_out) {
        return mcb_sva_iso_binary_search_mpi(spanner, spanner_weight, spanner_out, world, error, seed, block_size,
                combinations);
    };
    return detail::approx_spanner_mpi<Graph, WeightMap, CycleOutputIterator, false>(g, weight, k, out, world, exact);
}

template<class Graph, class WeightMap, class CycleOutputIterator>
typename boost::property_traits<WeightMap>::value_type approx_mcb_sva_iso_binary_search_tbb_mpi(const Graph &g,
        const WeightMap &weight, std::size_t k, CycleOutputIterator out, boost::mpi::communicator &world,
        double error = 1e-6, std::uint64_t seed = std::random_device { }(), std::size_t block_size = 16,
        std::size_t combinations = 0) {
    detail::check_approx_error(error);
    auto exact = [&](const Graph &spanner, const WeightMap &spanner_weight, CycleOutputIterator spanner_out) {
        return mcb_sva_iso_binary_search_tbb_mpi(spanner, spanner_weight, spanner_out, world, error, seed, block_size,
                combinations);
    };
    return detail::approx_spanner_mpi<Graph, WeightMap, CycleOutputIterator, true>(g, weight, k, out, world, exact);
}

/**
 * The directed graph version, with the binary search for the spanner. The cycles are
 * std::list<std::pair<Edge, int>>, and the result is the same as the one of
 * approx_mcb_sva_directed_iso_binary_search() with the seed of the process of rank 0.
 */
template<class Graph, class WeightMap, class CycleOutputIterator>
typename boost::property_traits<WeightMap>::value_type approx_mcb_sva_directed_iso_binary_search_mpi(const Graph &g,
        const WeightMap &weight_map, std::size_t k, CycleOutputIterator out, boost::mpi::communicator &world,
        double error = 1e-6, std::uint64_t seed = std::random_device { }(), std::size_t block_size = 16,
        std::size_t combinations = 0) {
    detail::check_approx_error(error);
    // the seed of the process of rank 0 is the one which is used
    boost::mpi::broadcast(world, seed, 0);
    auto exact = [&](const auto &spanner, const auto &spanner_weights, auto spanner_out) {
        return mcb_sva_directed_iso_binary_search_mpi(spanner, spanner_weights, spanner_out, world, error, seed,
                block_size, combinations);
    };
    return detail::approx_directed_spanner_mpi<Graph, WeightMap, CycleOutputIterator, false>(g, weight_map, k, out,
            world, exact);
}

template<class Graph, class WeightMap, class CycleOutputIterator>
typename boost::property_traits<WeightMap>::value_type approx_mcb_sva_directed_iso_binary_search_tbb_mpi(
        const Graph &g, const WeightMap &weight_map, std::size_t k, CycleOutputIterator out,
        boost::mpi::communicator &world, double error = 1e-6, std::uint64_t seed = std::random_device { }(),
        std::size_t block_size = 16, std::size_t combinations = 0) {
    detail::check_approx_error(error);
    boost::mpi::broadcast(world, seed, 0);
    auto exact = [&](const auto &spanner, const auto &spanner_weights, auto spanner_out) {
        return mcb_sva_directed_iso_binary_search_tbb_mpi(spanner, spanner_weights, spanner_out, world, error, seed,
                block_size, combinations);
    };
    return detail::approx_directed_spanner_mpi<Graph, WeightMap, CycleOutputIterator, true>(g, weight_map, k, out,
            world, exact);
}

} // parmcb

#endif
