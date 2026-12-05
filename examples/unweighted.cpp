//    Copyright (C) Dimitrios Michail 2019 - 2026.
// Distributed under the Boost Software License, Version 1.0.
//    (See accompanying file LICENSE_1_0.txt or copy at
//          https://www.boost.org/LICENSE_1_0.txt)

/*
 * Unweighted graphs: the algorithms do not take weights, they search with a breadth first search, and they are
 * faster than the weighted ones. They work directly on graphs with multiple edges and self loops. The weighted
 * algorithms need a wrapper for such graphs, which is also shown, with all the weights equal to one.
 */

#include <cstdlib>
#include <functional>
#include <iostream>
#include <iterator>
#include <list>

#include <boost/graph/adjacency_list.hpp>

#include <parmcb/parmcb.hpp>

#include "common.hpp"

using namespace boost;

typedef adjacency_list<vecS, vecS, undirectedS, no_property, property<edge_weight_t, double>> Graph;
typedef graph_traits<Graph>::edge_descriptor Edge;
typedef std::list<std::list<Edge>> Cycles;

int main() {
    //   0 -- 1 -- 2
    //   |    |    |        and a second edge between 0 and 1, and a self loop at 4
    //   3 -- 4 -- 5
    //   |    |    |
    //   6 -- 7 -- 8
    Graph graph(9);
    auto weight = get(edge_weight, graph);
    const int edges[][2] = { {0, 1}, {1, 2}, {3, 4}, {4, 5}, {6, 7}, {7, 8}, {0, 3}, {3, 6}, {1, 4}, {4, 7}, {2, 5}, {5, 8},
            {0, 1}, {4, 4} };
    for (const auto &e : edges) {
        weight[add_edge(e[0], e[1], graph).first] = 1.0;
    }

    // the cycles are lists of edges, and the result is their total length
    Cycles cycles;
    const std::size_t length = parmcb::mcb_sva_signed_unweighted(graph, std::back_inserter(cycles));
    std::cout << "Unweighted: " << cycles.size() << " cycles of total length " << length << std::endl;
    examples::print_cycles(graph, cycles);

    // the same with TBB gives exactly the same cycles
    Cycles parallel_cycles;
    const std::size_t parallel_length = parmcb::mcb_sva_signed_unweighted_tbb(graph, std::back_inserter(parallel_cycles));
    std::cout << "Unweighted with TBB: total length " << parallel_length << std::endl;

    // the weighted algorithm with the wrapper which handles multiple edges and self loops
    typedef std::back_insert_iterator<Cycles> Out;
    typedef property_map<Graph, edge_weight_t>::type WeightMap;
    auto wrapped = parmcb::add_multiple_edges_and_self_loops_support<Graph, WeightMap, Out>(
            parmcb::mcb_sva_signed<Graph, WeightMap, Out>);
    Cycles weighted_cycles;
    const double weighted = wrapped(graph, weight, std::back_inserter(weighted_cycles));
    std::cout << "Weighted with the wrapper: weight " << weighted << std::endl;

    bool ok = true;
    ok &= examples::expect(parmcb::is_undirected_cycle_basis(graph, cycles), "the cycles are a cycle basis");
    ok &= examples::expect(cycles.size() == num_edges(graph) - num_vertices(graph) + 1, "a basis has m - n + 1 cycles");
    ok &= examples::expect(parallel_length == length && parallel_cycles == cycles, "TBB gives the same cycles");
    ok &= examples::expect(static_cast<double>(length) == weighted, "the weighted algorithm gives the same weight");
    return ok ? EXIT_SUCCESS : EXIT_FAILURE;
}
