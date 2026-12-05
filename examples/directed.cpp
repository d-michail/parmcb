//    Copyright (C) Dimitrios Michail 2019 - 2026.
// Distributed under the Boost Software License, Version 1.0.
//    (See accompanying file LICENSE_1_0.txt or copy at
//          https://www.boost.org/LICENSE_1_0.txt)

/*
 * Directed graphs. A cycle of a directed graph is a cycle of its underlying undirected graph, where every edge is
 * used forwards or backwards. The algorithm is randomized (it computes modulo a random prime): the basis is always a
 * cycle basis, and it is a minimum one with probability at least 1 - error.
 */

#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <iterator>
#include <list>

#include <boost/graph/adjacency_list.hpp>

#include <parmcb/parmcb.hpp>

#include "common.hpp"

using namespace boost;

typedef adjacency_list<vecS, vecS, directedS, no_property, property<edge_weight_t, double>> Digraph;
typedef graph_traits<Digraph>::edge_descriptor Edge;
// a directed cycle is a list of edges with a coefficient, +1 if the cycle follows the edge and -1 if it goes against it
typedef std::list<std::list<std::pair<Edge, int>>> Cycles;

int main() {
    Digraph graph = examples::random_graph<Digraph>(60, 150, 3, 9);
    auto weight = get(edge_weight, graph);
    std::cout << "Digraph with " << num_vertices(graph) << " vertices and " << num_edges(graph) << " edges" << std::endl;

    // the error probability and the seed, which makes the run repeatable
    const double error = 1e-6;
    const std::uint64_t seed = 12345;

    Cycles cycles;
    const double mcb_weight = parmcb::mcb_sva_directed(graph, weight, std::back_inserter(cycles), error, seed);
    std::cout << "mcb_sva_directed: weight " << mcb_weight << ", " << cycles.size() << " cycles" << std::endl;

    Cycles parallel_cycles;
    const double parallel_weight = parmcb::mcb_sva_directed_tbb(graph, weight, std::back_inserter(parallel_cycles), error, seed);
    std::cout << "mcb_sva_directed_tbb: weight " << parallel_weight << std::endl;

    // a prime which you choose, instead of random ones. It has to be a prime, which is large enough for the graph.
    Cycles fixed_cycles;
    const double fixed_weight = parmcb::mcb_sva_directed_fixed_prime(graph, weight, std::back_inserter(fixed_cycles),
            static_cast<std::uint64_t>(2147483647));
    std::cout << "mcb_sva_directed_fixed_prime: weight " << fixed_weight << std::endl;

    // the first cycle, with the sign of every edge
    std::cout << "First cycle:";
    for (const auto &edge : cycles.front()) {
        std::cout << " " << (edge.second > 0 ? "+" : "-") << source(edge.first, graph) << "->" << target(edge.first, graph);
    }
    std::cout << std::endl;

    bool ok = true;
    ok &= examples::expect(parmcb::is_directed_cycle_basis(graph, cycles), "the cycles are a directed cycle basis");
    ok &= examples::expect(parallel_weight == mcb_weight, "TBB finds the same weight");
    ok &= examples::expect(fixed_weight == mcb_weight, "the fixed prime finds the same weight");
    ok &= examples::expect(cycles.size() == num_edges(graph) - num_vertices(graph) + 1, "a basis has m - n + 1 cycles");
    return ok ? EXIT_SUCCESS : EXIT_FAILURE;
}
