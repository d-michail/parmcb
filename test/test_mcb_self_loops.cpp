//    Copyright (C) Dimitrios Michail 2019 - 2026.
// Distributed under the Boost Software License, Version 1.0.
//    (See accompanying file LICENSE_1_0.txt or copy at
//          https://www.boost.org/LICENSE_1_0.txt)

#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"

#include <iostream>

#include <boost/graph/adjacency_list.hpp>
#include <boost/property_map/property_map.hpp>

#include <parmcb/parmcb.hpp>
#include <parmcb/util.hpp>
#include <parmcb/wrappers.hpp>

using namespace boost;
typedef adjacency_list<vecS, vecS, undirectedS, no_property, property<edge_weight_t, double> > Graph;
typedef graph_traits<Graph>::edge_descriptor Edge;

void create_graph(Graph& graph) {
    property_map<Graph, edge_weight_t>::type weight = get(edge_weight, graph);

    auto v1 = add_vertex(graph);
    auto v2 = add_vertex(graph);
    auto v3 = add_vertex(graph);
    auto v4 = add_vertex(graph);
    auto v5 = add_vertex(graph);
    auto v6 = add_vertex(graph);
    auto v7 = add_vertex(graph);
    auto v8 = add_vertex(graph);

    auto e12 = add_edge(v1, v2, graph).first;
    weight[e12] = 1.0;
    auto e11 = add_edge(v1, v1, graph).first;
    weight[e11] = 5.0;
    auto e15 = add_edge(v1, v5, graph).first;
    weight[e15] = 1.0;
    auto e17 = add_edge(v1, v7, graph).first;
    weight[e17] = 1.0;
    auto e23 = add_edge(v2, v3, graph).first;
    weight[e23] = 1.0;
    auto e22 = add_edge(v2, v2, graph).first;
    weight[e22] = 7.0;    
    auto e24 = add_edge(v2, v4, graph).first;
    weight[e24] = 1.0;
    auto e38 = add_edge(v3, v8, graph).first;
    weight[e38] = 1.0;
    auto e36 = add_edge(v3, v6, graph).first;
    weight[e36] = 1.0;
    auto e57 = add_edge(v5, v7, graph).first;
    weight[e57] = 1.0;
    auto e58 = add_edge(v5, v8, graph).first;
    weight[e58] = 1.0;
    auto e55 = add_edge(v5, v5, graph).first;
    weight[e55] = 25.0;    
    auto e84 = add_edge(v8, v4, graph).first;
    weight[e84] = 1.0;
    auto e46 = add_edge(v4, v6, graph).first;
    weight[e46] = 1.0;
    auto e76 = add_edge(v7, v6, graph).first;
    weight[e76] = 1.0;
}

TEST_CASE("sequential sva signed with self loops"){
    Graph graph;
    create_graph(graph);
    property_map<Graph, edge_weight_t>::type weight = get(edge_weight, graph);

    CHECK(num_vertices(graph) == 8);
    CHECK(num_edges(graph) == 15);

    std::list<std::list<Edge>> cycles;
    auto wrapped_mcb_sva_signed = parmcb::add_multiple_edges_and_self_loops_support<Graph, decltype(weight), std::back_insert_iterator<std::list<std::list<Edge>>>>(parmcb::mcb_sva_signed<Graph, decltype(weight), std::back_insert_iterator<std::list<std::list<Edge>>>>);    
    double mcb_weight = wrapped_mcb_sva_signed(graph, weight, std::back_inserter(cycles));

    for (auto it = cycles.begin(); it != cycles.end(); it++) {
        auto cycle = *it;
        CHECK(parmcb::is_cycle(graph, cycle));
    }

    CHECK(cycles.size() == 8);
    // The weight of the whole basis, including the cycles which are not self-loops. The value was verified with a
    // brute force enumeration of all the cycles of the graph. A smaller value (37) was the result of a bug
    // which did not count the weight of the cycles of the graph without the self-loops.
    CHECK(mcb_weight == 58.0);
}

#ifdef PARMCB_HAVE_TBB
TEST_CASE("parallel sva signed with self loops"){

    Graph graph;
    create_graph(graph);
    property_map<Graph, edge_weight_t>::type weight = get(edge_weight, graph);

    CHECK(num_vertices(graph) == 8);
    CHECK(num_edges(graph) == 15);

    std::list<std::list<Edge>> cycles;
    auto wrapped_mcb_sva_signed = parmcb::add_multiple_edges_and_self_loops_support_tbb<Graph, decltype(weight), std::back_insert_iterator<std::list<std::list<Edge>>>>(parmcb::mcb_sva_signed<Graph, decltype(weight), std::back_insert_iterator<std::list<std::list<Edge>>>>);    
    double mcb_weight = wrapped_mcb_sva_signed(graph, weight, std::back_inserter(cycles));

    for (auto it = cycles.begin(); it != cycles.end(); it++) {
        auto cycle = *it;
        CHECK(parmcb::is_cycle(graph, cycle));
    }

    CHECK(cycles.size() == 8);
    // The weight of the whole basis, including the cycles which are not self-loops. The value was verified with a
    // brute force enumeration of all the cycles of the graph. A smaller value (37) was the result of a bug
    // which did not count the weight of the cycles of the graph without the self-loops.
    CHECK(mcb_weight == 58.0);
}
#endif


