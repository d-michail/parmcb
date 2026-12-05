#ifndef PARMCB_MPI_SVA_DIRECTED_ISO_BS_HPP_
#define PARMCB_MPI_SVA_DIRECTED_ISO_BS_HPP_

//    Copyright (C) Dimitrios Michail 2019 - 2026.
// Distributed under the Boost Software License, Version 1.0.
//    (See accompanying file LICENSE_1_0.txt or copy at
//          https://www.boost.org/LICENSE_1_0.txt)

#include <boost/graph/graph_traits.hpp>
#include <boost/property_map/property_map.hpp>

#include <boost/mpi/collectives.hpp>
#include <boost/mpi/communicator.hpp>
#include <boost/serialization/vector.hpp>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <list>
#include <random>
#include <stdexcept>
#include <utility>
#include <vector>

#include <parmcb/config.hpp>
#include <parmcb/parmcb_sva_directed_iso_bs.hpp>
#include <parmcb/mpi/isometric_cycles.hpp>

namespace parmcb {

namespace detail {

/**
 * Choose the result of the processes which is the lightest one, and the one of the first run among the ones with the
 * same weight, which is the choice of the sequential algorithm. The result of a process is a status, the number of
 * its best run and the cycles of the run: the status is 1 if the process has a run, 0 if it has none, and 2 if one of
 * its runs failed.
 *
 * @return the number of the process, or the maximum value of std::size_t if a run failed or there is no run
 */
template<class W>
std::size_t choose_best_run_result(const std::vector<std::vector<std::uint64_t>> &packed,
        const std::vector<W> &weights) {
    const std::size_t none = static_cast<std::size_t>(-1);
    std::size_t chosen = none;
    for (std::size_t q = 0; q < packed.size(); q++) {
        if (packed[q][0] == 2) {
            return none;
        }
        if (packed[q][0] != 1) {
            continue;
        }
        if (chosen == none || weights[q] < weights[chosen]
                || (!(weights[chosen] < weights[q]) && packed[q][1] < packed[chosen][1])) {
            chosen = q;
        }
    }
    return chosen;
}

/**
 * The MPI version of the binary search algorithm for directed graphs. The processes share the construction of the
 * shortest path trees and the detection of the isometric cycles, and then every process does some of the runs of the
 * algorithm, which are independent as every run has its own prime. The result is the same as the one of the
 * sequential algorithm with the same seed, whatever the number of processes.
 */
template<class Graph, class WeightMap, class CycleOutputIterator, bool Parallel>
typename boost::property_traits<WeightMap>::value_type mcb_sva_directed_iso_bs_mpi_impl(const Graph &g,
        const WeightMap &weight_map, CycleOutputIterator out, boost::mpi::communicator &world, double error,
        std::uint64_t seed, std::size_t block_size, std::size_t combinations) {
    typedef typename boost::graph_traits<Graph>::edge_descriptor Edge;
    typedef typename boost::property_traits<WeightMap>::value_type W;
    typedef std::vector<std::pair<std::uint32_t, int>> Entries;

    if (!(error > 0.0 && error < 1.0)) {
        throw std::invalid_argument("error probability must be in (0,1)");
    }
    // the seed of the process of rank 0 is the one which is used
    boost::mpi::broadcast(world, seed, 0);

    PARMCB_PHASE(phase_total, PHASE_TOTAL);
    PARMCB_INFO("mpi_rank", static_cast<std::uint64_t>(world.rank()));
    PARMCB_INFO("mpi_size", static_cast<std::uint64_t>(world.size()));
    PARMCB_PHASE(phase_index, PHASE_INDEX);
    DirectedIndex<Graph> index(g);
    const std::size_t d = index.cycle_space_dimension();
    auto weights = checked_weights<Graph, WeightMap>(index, weight_map);
    PARMCB_PHASE_END(phase_index);
    if (d == 0) {
        return W();
    }
    {
        // all the processes must fail together, also the ones which have no run
        std::mt19937_64 unused(0);
        random_small_prime(d, index.num_vertices(), unused);
    }

    /*
     * The isometric cycles of the simple graph, found by all the processes
     */
    DirectedSimpleGraph<W> structure = build_directed_simple_graph<Graph, W>(index, weights);
    const auto &simple = structure.simple;
    auto simple_weight = boost::get(boost::edge_weight, simple);
    auto walks = mpi_detail::distributed_isometric_cycles<typename DirectedSimpleGraph<W>::Simple,
            decltype(simple_weight), Parallel>(simple, simple_weight, world);

    /*
     * The process of rank 0 makes the oriented cycles, sorts them and sends the ones of the coordinates to the others
     */
    DirectedIsometricCycles<Graph, W> isometric;
    std::vector<std::uint64_t> offsets;
    std::vector<std::uint32_t> flat_index;
    std::vector<int> flat_coefficient;
    std::vector<W> sorted_weights;
    if (world.rank() == 0) {
        PARMCB_PHASE(phase_setup, PHASE_SETUP);
        std::vector<Entries> all_full;
        all_full.reserve(walks.size());
        std::vector<std::pair<std::size_t, std::size_t>> steps;
        for (std::size_t c = 0; c < walks.size(); c++) {
            steps.clear();
            for (std::size_t s = walks.offsets[c]; s < walks.offsets[c + 1]; s++) {
                steps.emplace_back(walks.from[s], walks.to[s]);
            }
            all_full.push_back(directed_cycle_of_steps<Graph, W>(structure, steps));
        }
        isometric = finish_directed_isometric_cycles<Graph, W>(index, weights, std::move(all_full));
        PARMCB_COUNT(COUNTER_CANDIDATES, isometric.full.size());
        offsets.push_back(0);
        for (const auto &entries : isometric.coordinates) {
            for (const auto &entry : entries) {
                flat_index.push_back(entry.first);
                flat_coefficient.push_back(entry.second);
            }
            offsets.push_back(flat_index.size());
        }
        sorted_weights = isometric.weights;
        PARMCB_PHASE_END(phase_setup);
    }
    {
        PARMCB_PHASE(phase_broadcast, PHASE_MPI_BROADCAST);
        boost::mpi::broadcast(world, offsets, 0);
        boost::mpi::broadcast(world, flat_index, 0);
        boost::mpi::broadcast(world, flat_coefficient, 0);
        boost::mpi::broadcast(world, sorted_weights, 0);
        PARMCB_PHASE_END(phase_broadcast);
    }
    std::vector<Entries> coordinates(sorted_weights.size());
    for (std::size_t c = 0; c < coordinates.size(); c++) {
        for (std::size_t i = offsets[c]; i < offsets[c + 1]; i++) {
            coordinates[c].emplace_back(flat_index[i], flat_coefficient[i]);
        }
    }

    /*
     * The runs, with a seed per run, are divided among the processes
     */
    const std::size_t runs = std::max<std::size_t>(1,
            static_cast<std::size_t>(std::ceil(std::log(error) / std::log(0.125))));
    std::vector<std::uint64_t> run_seeds(runs);
    {
        std::mt19937_64 master(seed);
        for (auto &s : run_seeds) {
            s = master();
        }
    }
    const std::size_t blocks = (coordinates.size() + block_size - 1) / block_size;
    DirectedBsRun<W> best;
    std::size_t best_run = 0;
    bool failed = false;
    for (std::size_t r = static_cast<std::size_t>(world.rank()); r < runs; r += static_cast<std::size_t>(world.size())) {
        auto run = mcb_directed_bs_attempts<W, Parallel>(coordinates, sorted_weights, d, index.num_vertices(),
                blocks, block_size, combinations, run_seeds[r]);
        if (!run.success) {
            failed = true;
            break;
        }
        if (!best.success || run.weight < best.weight) {
            best = std::move(run);
            best_run = r;
        }
    }

    /*
     * The process of rank 0 chooses the lightest run, and the first one of the runs of the same weight
     */
    std::vector<std::uint64_t> packed;
    packed.push_back(failed ? 2 : (best.success ? 1 : 0));
    packed.push_back(best_run);
    packed.insert(packed.end(), best.chosen.begin(), best.chosen.end());
    W local_weight = best.success ? best.weight : W();
    std::vector<std::vector<std::uint64_t>> all_packed;
    std::vector<W> all_weights;
    {
        PARMCB_PHASE(phase_reduce, PHASE_MPI_REDUCE);
        boost::mpi::gather(world, packed, all_packed, 0);
        boost::mpi::gather(world, local_weight, all_weights, 0);
        PARMCB_PHASE_END(phase_reduce);
    }
    int status = 0;
    W result_weight = W();
    if (world.rank() == 0) {
        const std::size_t chosen_rank = choose_best_run_result(all_packed, all_weights);
        if (chosen_rank == static_cast<std::size_t>(-1)) {
            status = 1;
        }
        if (status == 0) {
            PARMCB_PHASE(phase_output, PHASE_OUTPUT);
            const auto &chosen = all_packed[chosen_rank];
            for (std::size_t i = 2; i < chosen.size(); i++) {
                std::list<std::pair<Edge, int>> cycle;
                for (const auto &entry : isometric.full[chosen[i]]) {
                    cycle.emplace_back(index.edge(entry.first), entry.second);
                }
                *out++ = std::move(cycle);
            }
            result_weight = all_weights[chosen_rank];
            PARMCB_PHASE_END(phase_output);
        }
    }
    boost::mpi::broadcast(world, status, 0);
    if (status != 0) {
        throw std::runtime_error("too many unlucky primes, giving up");
    }
    boost::mpi::broadcast(world, result_weight, 0);
    return result_weight;
}

} // detail

/**
 * MPI version of mcb_sva_directed_iso_binary_search(). All the processes call it with the same graph and the
 * same arguments. The cycles are output at the process of rank 0, and all the processes return the weight.
 * The result is the same as the one of the sequential algorithm with the same seed.
 */
template<class Graph, class WeightMap, class CycleOutputIterator>
typename boost::property_traits<WeightMap>::value_type mcb_sva_directed_iso_binary_search_mpi(const Graph &g,
        const WeightMap &weight_map, CycleOutputIterator out, boost::mpi::communicator &world, double error = 1e-6,
        std::uint64_t seed = std::random_device { }(), std::size_t block_size = 16, std::size_t combinations = 0) {
    return detail::mcb_sva_directed_iso_bs_mpi_impl<Graph, WeightMap, CycleOutputIterator, false>(g, weight_map, out,
            world, error, seed, block_size, combinations);
}

#ifdef PARMCB_HAVE_TBB

/**
 * MPI version which also uses the threads of every process.
 */
template<class Graph, class WeightMap, class CycleOutputIterator>
typename boost::property_traits<WeightMap>::value_type mcb_sva_directed_iso_binary_search_tbb_mpi(const Graph &g,
        const WeightMap &weight_map, CycleOutputIterator out, boost::mpi::communicator &world, double error = 1e-6,
        std::uint64_t seed = std::random_device { }(), std::size_t block_size = 16, std::size_t combinations = 0) {
    return detail::mcb_sva_directed_iso_bs_mpi_impl<Graph, WeightMap, CycleOutputIterator, true>(g, weight_map, out,
            world, error, seed, block_size, combinations);
}

#endif

} // parmcb

#endif
