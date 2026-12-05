//    Copyright (C) Dimitrios Michail 2019 - 2026.
// Distributed under the Boost Software License, Version 1.0.
//    (See accompanying file LICENSE_1_0.txt or copy at
//          https://www.boost.org/LICENSE_1_0.txt)

/*
 * Parallel algorithms with TBB. All the algorithms for undirected graphs find a minimum cycle basis, so they give the
 * same weight, only the speed is different. The algorithms with the suffix _tbb use all the cores, unless they are
 * limited as below.
 */

#include <chrono>
#include <cstdlib>
#include <functional>
#include <iostream>
#include <list>

#include <boost/graph/adjacency_list.hpp>

#include <parmcb/parmcb.hpp>

#include "common.hpp"

using namespace boost;

typedef adjacency_list<vecS, vecS, undirectedS, no_property, property<edge_weight_t, double>> Graph;
typedef graph_traits<Graph>::edge_descriptor Edge;
typedef std::list<std::list<Edge>> Cycles;

int main(int argc, char *argv[]) {
    // optionally, the number of threads
    if (argc > 1) {
        parmcb::set_global_tbb_concurrency(std::atoi(argv[1]));
    }

    Graph graph = examples::random_graph<Graph>(250, 700, 1, 9);
    auto weight = get(edge_weight, graph);
    std::cout << "Graph with " << num_vertices(graph) << " vertices and " << num_edges(graph) << " edges" << std::endl;

    struct Algorithm {
        const char *name;
        std::function<double(Cycles &)> run;
    };
    // the signed graph algorithm, and the algorithms which search among the cycles of shortest path trees
    const Algorithm algorithms[] = {
        { "mcb_sva_signed", [&](Cycles &c) { return parmcb::mcb_sva_signed(graph, weight, std::back_inserter(c)); } },
        { "mcb_sva_signed_tbb", [&](Cycles &c) { return parmcb::mcb_sva_signed_tbb(graph, weight, std::back_inserter(c)); } },
        { "mcb_sva_fvs_trees_tbb", [&](Cycles &c) { return parmcb::mcb_sva_fvs_trees_tbb(graph, weight, std::back_inserter(c)); } },
        { "mcb_sva_iso_trees_tbb", [&](Cycles &c) { return parmcb::mcb_sva_iso_trees_tbb(graph, weight, std::back_inserter(c)); } },
        { "mcb_sva_horton_trees_tbb", [&](Cycles &c) { return parmcb::mcb_sva_horton_trees_tbb(graph, weight, std::back_inserter(c)); } },
    };

    bool ok = true;
    double expected = -1.0;
    for (const Algorithm &algorithm : algorithms) {
        Cycles cycles;
        auto start = std::chrono::steady_clock::now();
        const double mcb_weight = algorithm.run(cycles);
        const double seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
        std::cout << algorithm.name << ": weight " << mcb_weight << ", " << cycles.size() << " cycles, " << seconds
                << " s" << std::endl;
        if (expected < 0.0) {
            expected = mcb_weight;
        }
        ok &= examples::expect(mcb_weight == expected, "all the algorithms find the same weight");
        ok &= examples::expect(parmcb::is_undirected_cycle_basis(graph, cycles), "the cycles are a cycle basis");
    }
    return ok ? EXIT_SUCCESS : EXIT_FAILURE;
}
