//    Copyright (C) Dimitrios Michail 2019 - 2026.
// Distributed under the Boost Software License, Version 1.0.
//    (See accompanying file LICENSE_1_0.txt or copy at
//          https://www.boost.org/LICENSE_1_0.txt)

/*
 * Certificates of optimality. The algorithms for undirected graphs which compute a support vector for every cycle
 * can output them, as a certificate that the cycles are a minimum cycle basis. The checker does not use the
 * algorithm: it checks that the cycles are a basis, that every cycle has an odd intersection with its support vector,
 * and that no lighter cycle has an odd intersection with it, which proves that the basis is a minimum one.
 */

#include <cstdlib>
#include <iostream>
#include <iterator>
#include <list>
#include <set>

#include <boost/graph/adjacency_list.hpp>

#include <parmcb/parmcb.hpp>

#include "common.hpp"

using namespace boost;

typedef adjacency_list<vecS, vecS, undirectedS, no_property, property<edge_weight_t, double>> Graph;
typedef graph_traits<Graph>::edge_descriptor Edge;
typedef std::list<std::list<Edge>> Cycles;

int main() {
    Graph graph = examples::random_graph<Graph>(80, 200, 9, 9);
    auto weight = get(edge_weight, graph);

    // the cycles and the certificate, a list of the edges of the support vector of every cycle
    Cycles cycles, certificate;
    const double mcb_weight = parmcb::mcb_sva_signed_certified(graph, weight, std::back_inserter(cycles), std::back_inserter(certificate));
    std::cout << "Weight " << mcb_weight << ", " << cycles.size() << " cycles and " << certificate.size()
            << " support vectors" << std::endl;

    // the check says why a basis is not accepted
    auto result = parmcb::check_minimum_cycle_basis(graph, weight, cycles, certificate);
    std::cout << "Checker: " << (result.valid ? "a minimum cycle basis" : result.reason) << std::endl;

    // A cycle basis which is not a minimum one is rejected. Replace the lightest cycle by the sum of itself and the
    // heaviest one (the edges which are in exactly one of them), which gives another basis, with a larger weight.
    Cycles tampered = cycles;
    auto cycle_weight = [&](const std::list<Edge> &c) {
        double sum = 0.0;
        for (const Edge &e : c) {
            sum += get(weight, e);
        }
        return sum;
    };
    auto lightest = tampered.begin(), heaviest = tampered.begin();
    for (auto it = tampered.begin(); it != tampered.end(); ++it) {
        if (cycle_weight(*it) < cycle_weight(*lightest)) {
            lightest = it;
        }
        if (cycle_weight(*it) > cycle_weight(*heaviest)) {
            heaviest = it;
        }
    }
    std::set<Edge> sum(lightest->begin(), lightest->end());
    for (const Edge &e : *heaviest) {
        if (!sum.erase(e)) {
            sum.insert(e);
        }
    }
    lightest->assign(sum.begin(), sum.end());
    auto rejected = parmcb::check_minimum_cycle_basis(graph, weight, tampered, certificate);
    std::cout << "Checker for the changed cycles: " << (rejected.valid ? "accepted" : rejected.reason) << std::endl;

    // the same with TBB, and with the algorithms which search the candidate cycles
    Cycles tbb_cycles, tbb_certificate;
    parmcb::mcb_sva_signed_tbb_certified(graph, weight, std::back_inserter(tbb_cycles), std::back_inserter(tbb_certificate));
    Cycles iso_cycles, iso_certificate;
    parmcb::mcb_sva_iso_trees_certified(graph, weight, std::back_inserter(iso_cycles), std::back_inserter(iso_certificate));

    bool ok = true;
    ok &= examples::expect(result.valid, "the certificate of the algorithm is accepted");
    ok &= examples::expect(!rejected.valid, "a changed basis is rejected");
    ok &= examples::expect(parmcb::is_minimum_cycle_basis(graph, weight, tbb_cycles, tbb_certificate), "TBB: accepted");
    ok &= examples::expect(parmcb::is_minimum_cycle_basis(graph, weight, iso_cycles, iso_certificate), "isometric cycles: accepted");
    return ok ? EXIT_SUCCESS : EXIT_FAILURE;
}
