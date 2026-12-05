//    Copyright (C) Dimitrios Michail 2019 - 2026.
// Distributed under the Boost Software License, Version 1.0.
//    (See accompanying file LICENSE_1_0.txt or copy at
//          https://www.boost.org/LICENSE_1_0.txt)

/*
 * Distributed algorithms with MPI, for a cluster. Every process builds the same graph and calls the algorithm. The
 * cycles are output at the process of rank 0, and all the processes return the weight. Run with for example
 *
 *     mpirun -np 4 ./example_mpi
 *
 * Every process can also use TBB for its cores (the _tbb_mpi versions); when there are several processes on a machine
 * limit the threads, or bind the processes to cores, so that they do not compete.
 */

#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <iterator>
#include <list>

#include <boost/graph/adjacency_list.hpp>
#include <boost/mpi/communicator.hpp>
#include <boost/mpi/environment.hpp>

#include <parmcb/parmcb.hpp>
#include <parmcb/mpi/parmcb.hpp>

#include "common.hpp"

using namespace boost;

typedef adjacency_list<vecS, vecS, undirectedS, no_property, property<edge_weight_t, double>> Graph;
typedef graph_traits<Graph>::edge_descriptor Edge;
typedef std::list<std::list<Edge>> Cycles;

int main(int argc, char *argv[]) {
    mpi::environment environment(argc, argv);
    mpi::communicator world;

    Graph graph = examples::random_graph<Graph>(200, 600, 6, 9);
    auto weight = get(edge_weight, graph);

    // the signed graph algorithm, the algorithm with the shortest path trees, and the binary search over the isometric
    // cycles, which is the fastest
    Cycles signed_cycles, trees_cycles, bs_cycles;
    const double weight_signed = parmcb::mcb_sva_signed_tbb_mpi(graph, weight, std::back_inserter(signed_cycles), world);
    const double weight_trees = parmcb::mcb_sva_fvs_trees_mpi(graph, weight, std::back_inserter(trees_cycles), world);
    const double weight_bs = parmcb::mcb_sva_iso_binary_search_mpi(graph, weight, std::back_inserter(bs_cycles), world, 1e-6, 42);
    // an approximation, with a bound of three times the minimum
    Cycles approximate_cycles;
    const double weight_approx = parmcb::approx_mcb_sva_iso_binary_search_mpi(graph, weight, 2, std::back_inserter(approximate_cycles), world, 1e-6, 42);

    bool ok = true;
    // every process returns the weight, and only the process of rank 0 has the cycles
    ok &= examples::expect(weight_signed == weight_trees && weight_trees == weight_bs, "the algorithms find the same weight");
    ok &= examples::expect(weight_approx >= weight_bs && weight_approx <= 3.0 * weight_bs, "the approximation is within its bound");
    if (world.rank() == 0) {
        std::cout << world.size() << " processes: weight " << weight_signed << ", " << signed_cycles.size() << " cycles" << std::endl;
        std::cout << "approximation with k = 2: weight " << weight_approx << std::endl;
        ok &= examples::expect(parmcb::is_undirected_cycle_basis(graph, signed_cycles), "signed: a cycle basis");
        ok &= examples::expect(parmcb::is_undirected_cycle_basis(graph, trees_cycles), "trees: a cycle basis");
        ok &= examples::expect(parmcb::is_undirected_cycle_basis(graph, bs_cycles), "binary search: a cycle basis");
        ok &= examples::expect(parmcb::is_undirected_cycle_basis(graph, approximate_cycles), "approximation: a cycle basis");
    } else {
        ok &= examples::expect(signed_cycles.empty() && bs_cycles.empty(), "the other processes have no cycles");
    }
    return ok ? EXIT_SUCCESS : EXIT_FAILURE;
}
