//    Copyright (C) Dimitrios Michail 2019 - 2026.
// Distributed under the Boost Software License, Version 1.0.
//    (See accompanying file LICENSE_1_0.txt or copy at
//          https://www.boost.org/LICENSE_1_0.txt)

/*
 * Approximation algorithms, which are faster than the exact ones, and give a cycle basis whose weight is at most a
 * given factor above the minimum.
 *
 *  - (2k-1)-approximation, for undirected and directed graphs: a spanner of the graph with stretch 2k-1 is built, and
 *    the exact algorithm runs on it. For k = 1 it is the exact algorithm.
 *  - 2-approximation with landmarks, for undirected graphs: the candidate cycles go through a sample of the vertices.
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

typedef adjacency_list<vecS, vecS, undirectedS, no_property, property<edge_weight_t, double>> Graph;
typedef adjacency_list<vecS, vecS, directedS, no_property, property<edge_weight_t, double>> Digraph;

int main() {
    bool ok = true;

    {
        Graph graph = examples::random_graph<Graph>(120, 330, 4, 9);
        auto weight = get(edge_weight, graph);
        typedef graph_traits<Graph>::edge_descriptor Edge;
        typedef std::list<std::list<Edge>> Cycles;

        Cycles exact_cycles;
        const double exact = parmcb::mcb_sva_signed(graph, weight, std::back_inserter(exact_cycles));
        std::cout << "Undirected graph, minimum weight " << exact << std::endl;

        for (std::size_t k : { 1, 2, 3 }) {
            Cycles cycles;
            const double approximate = parmcb::approx_mcb_sva_signed(graph, weight, k, std::back_inserter(cycles));
            std::cout << "  k = " << k << ": weight " << approximate << " (at most " << (2 * k - 1) << " times "
                    << exact << ")" << std::endl;
            ok &= examples::expect(approximate >= exact && approximate <= (2.0 * k - 1.0) * exact, "weight within the bound");
            ok &= examples::expect(parmcb::is_undirected_cycle_basis(graph, cycles), "the cycles are a cycle basis");
        }

        // the 2-approximation with landmarks: the number of landmarks and the seed are optional
        Cycles cycles;
        const double approximate = parmcb::approx2_mcb_sva_landmark_trees(graph, weight, std::back_inserter(cycles), 1);
        std::cout << "  landmarks: weight " << approximate << " (at most 2 times " << exact << ")" << std::endl;
        ok &= examples::expect(approximate >= exact && approximate <= 2.0 * exact, "landmarks: weight within the bound");
        ok &= examples::expect(parmcb::is_undirected_cycle_basis(graph, cycles), "landmarks: the cycles are a cycle basis");
    }

    {
        Digraph graph = examples::random_graph<Digraph>(60, 150, 5, 9);
        auto weight = get(edge_weight, graph);
        typedef graph_traits<Digraph>::edge_descriptor Edge;
        // a directed cycle is a list of edges with the coefficient +1 or -1
        typedef std::list<std::list<std::pair<Edge, int>>> Cycles;

        const double error = 1e-6;
        const std::uint64_t seed = 7;
        Cycles exact_cycles;
        const double exact = parmcb::mcb_sva_directed(graph, weight, std::back_inserter(exact_cycles), error, seed);
        std::cout << "Directed graph, minimum weight " << exact << std::endl;

        for (std::size_t k : { 1, 2, 3 }) {
            Cycles cycles;
            const double approximate = parmcb::approx_mcb_sva_directed(graph, weight, k, std::back_inserter(cycles), error, seed);
            std::cout << "  k = " << k << ": weight " << approximate << " (at most " << (2 * k - 1) << " times "
                    << exact << ")" << std::endl;
            ok &= examples::expect(approximate >= exact && approximate <= (2.0 * k - 1.0) * exact, "weight within the bound");
            ok &= examples::expect(parmcb::is_directed_cycle_basis(graph, cycles), "the cycles are a directed cycle basis");
        }
    }
    return ok ? EXIT_SUCCESS : EXIT_FAILURE;
}
