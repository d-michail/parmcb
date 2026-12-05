//    Copyright (C) Dimitrios Michail 2019 - 2026.
// Distributed under the Boost Software License, Version 1.0.
//    (See accompanying file LICENSE_1_0.txt or copy at
//          https://www.boost.org/LICENSE_1_0.txt)

/*
 * The binary search over the isometric cycles is the fastest exact algorithm. It is randomized (Monte Carlo): the
 * result is always a cycle basis, and it is a minimum one with probability at least 1 - error. For undirected graphs
 * the result can be checked, with the certificate of optimality, and the algorithm can be repeated until the check
 * passes. Then it never gives a wrong answer, and only its running time is random (Las Vegas).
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
typedef graph_traits<Graph>::edge_descriptor Edge;
typedef std::list<std::list<Edge>> Cycles;

int main() {
    Graph graph = examples::random_graph<Graph>(300, 900, 2, 9);
    auto weight = get(edge_weight, graph);

    Cycles exact_cycles;
    const double exact = parmcb::mcb_sva_signed(graph, weight, std::back_inserter(exact_cycles));
    std::cout << "mcb_sva_signed: weight " << exact << std::endl;

    // Monte Carlo: the error probability and the seed. The same seed gives the same cycles, also with TBB.
    const double error = 1e-6;
    Cycles cycles;
    const double weight_bs = parmcb::mcb_sva_iso_binary_search(graph, weight, std::back_inserter(cycles), error, 42);
    Cycles cycles_tbb;
    const double weight_tbb = parmcb::mcb_sva_iso_binary_search_tbb(graph, weight, std::back_inserter(cycles_tbb), error, 42);
    std::cout << "mcb_sva_iso_binary_search: weight " << weight_bs << ", with TBB " << weight_tbb << std::endl;

    // Las Vegas: repeat with another seed until the certificate shows that the basis is a minimum one. The check does not
    // depend on the algorithm. A large error makes the search faster, and less safe, so the repetition may be needed.
    double sloppy_error = 0.5;
    std::size_t attempts = 0;
    Cycles checked_cycles;
    double checked_weight = 0.0;
    for (std::uint64_t seed = 1;; seed++) {
        checked_cycles.clear();
        Cycles certificate;
        checked_weight = parmcb::mcb_sva_iso_binary_search_certified(graph, weight, std::back_inserter(checked_cycles),
                std::back_inserter(certificate), sloppy_error, seed);
        attempts++;
        if (parmcb::is_minimum_cycle_basis(graph, weight, checked_cycles, certificate)) {
            break;
        }
    }
    std::cout << "Las Vegas with error " << sloppy_error << ": weight " << checked_weight << " after " << attempts
            << " attempt(s)" << std::endl;

    bool ok = true;
    ok &= examples::expect(parmcb::is_undirected_cycle_basis(graph, cycles), "the cycles are a cycle basis");
    ok &= examples::expect(weight_bs == exact, "the binary search finds the minimum weight");
    ok &= examples::expect(weight_tbb == weight_bs && cycles_tbb == cycles, "TBB gives the same cycles");
    ok &= examples::expect(checked_weight == exact, "the checked basis is a minimum one");
    return ok ? EXIT_SUCCESS : EXIT_FAILURE;
}
