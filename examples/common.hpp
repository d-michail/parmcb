#ifndef PARMCB_EXAMPLES_COMMON_HPP_
#define PARMCB_EXAMPLES_COMMON_HPP_

//    Copyright (C) Dimitrios Michail 2019 - 2026.
// Distributed under the Boost Software License, Version 1.0.
//    (See accompanying file LICENSE_1_0.txt or copy at
//          https://www.boost.org/LICENSE_1_0.txt)

/*
 * Helpers shared by the examples: a random graph, which is the same on every machine, and the printing of cycles.
 */

#include <algorithm>
#include <cstddef>
#include <iostream>
#include <random>
#include <set>
#include <type_traits>
#include <utility>

#include <boost/graph/adjacency_list.hpp>

namespace examples {

/**
 * A connected random graph without loops and multiple edges: a path through all the vertices, and random edges,
 * with the weights 1, 2, ..., max_weight. The generator is the same in all the standard libraries, so the graph and
 * the results are the same on all the machines.
 */
template<class Graph>
Graph random_graph(std::size_t n, std::size_t m, unsigned seed, unsigned max_weight) {
    const bool directed = std::is_same<typename Graph::directed_category, boost::directed_tag>::value;
    std::mt19937 rng(seed);
    Graph g(n);
    auto weight = boost::get(boost::edge_weight, g);
    std::set<std::pair<std::size_t, std::size_t>> used;
    auto add = [&](std::size_t a, std::size_t b) {
        if (!directed && a > b) {
            std::swap(a, b);
        }
        if (a == b || !used.insert(std::make_pair(a, b)).second) {
            return false;
        }
        weight[boost::add_edge(a, b, g).first] = 1.0 + rng() % max_weight;
        return true;
    };
    for (std::size_t v = 0; v + 1 < n; v++) {
        add(v, v + 1);
    }
    while (used.size() < m) {
        add(rng() % n, rng() % n);
    }
    return g;
}

/** Print the cycles, one per line, as lists of edges "source-target". */
template<class Graph, class Cycles>
void print_cycles(const Graph &g, const Cycles &cycles) {
    auto index = boost::get(boost::vertex_index, g);
    for (const auto &cycle : cycles) {
        for (const auto &e : cycle) {
            std::cout << " " << index[boost::source(e, g)] << "-" << index[boost::target(e, g)];
        }
        std::cout << std::endl;
    }
}

/** The sum of the weights of the edges of the cycles. */
template<class Graph, class WeightMap, class Cycles>
double total_weight(const Graph &, const WeightMap &weight, const Cycles &cycles) {
    double sum = 0.0;
    for (const auto &cycle : cycles) {
        for (const auto &e : cycle) {
            sum += boost::get(weight, e);
        }
    }
    return sum;
}

/** Print the message and return false, if the condition does not hold. Used for the checks of the examples. */
inline bool expect(bool condition, const char *message) {
    if (!condition) {
        std::cerr << "FAILED: " << message << std::endl;
    }
    return condition;
}

} // examples

#endif
