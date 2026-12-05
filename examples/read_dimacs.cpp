//    Copyright (C) Dimitrios Michail 2019 - 2026.
// Distributed under the Boost Software License, Version 1.0.
//    (See accompanying file LICENSE_1_0.txt or copy at
//          https://www.boost.org/LICENSE_1_0.txt)

/*
 * Read a graph from a file in the DIMACS format, compute a minimum cycle basis, and print it. The file is the first
 * argument, by default data/example.gr. Lines "p edge n m" give the number of vertices and edges, lines "e u v w" an
 * edge with a weight (the vertices are numbered from one), and lines which start with c are comments.
 */

#include <cstdio>
#include <cstdlib>
#include <iostream>
#include <iterator>
#include <list>

#include <boost/graph/adjacency_list.hpp>

#include <parmcb/parmcb.hpp>

#include "common.hpp"

using namespace boost;

typedef adjacency_list<vecS, vecS, undirectedS, no_property, property<edge_weight_t, double>> Graph;
typedef graph_traits<Graph>::edge_descriptor Edge;

int main(int argc, char *argv[]) {
    const char *filename = argc > 1 ? argv[1] : "data/example.gr";
    FILE *fp = fopen(filename, "r");
    if (fp == nullptr) {
        std::cerr << "cannot open " << filename << std::endl;
        return EXIT_FAILURE;
    }
    Graph graph;
    parmcb::read_dimacs_from_file(fp, graph);
    fclose(fp);
    std::cout << "Graph with " << num_vertices(graph) << " vertices and " << num_edges(graph) << " edges" << std::endl;

    auto weight = get(edge_weight, graph);
    std::list<std::list<Edge>> cycles;
    const double mcb_weight = parmcb::mcb_sva_signed(graph, weight, std::back_inserter(cycles));
    std::cout << "MCB weight " << mcb_weight << ", the cycles (the vertices are numbered from zero):" << std::endl;
    examples::print_cycles(graph, cycles);

    bool ok = examples::expect(parmcb::is_undirected_cycle_basis(graph, cycles), "the cycles are a cycle basis");
    ok &= examples::expect(examples::total_weight(graph, weight, cycles) == mcb_weight, "the weight is the one of the cycles");
    return ok ? EXIT_SUCCESS : EXIT_FAILURE;
}
