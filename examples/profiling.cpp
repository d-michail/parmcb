//    Copyright (C) Dimitrios Michail 2019 - 2026.
// Distributed under the Boost Software License, Version 1.0.
//    (See accompanying file LICENSE_1_0.txt or copy at
//          https://www.boost.org/LICENSE_1_0.txt)

/*
 * Measurements of the parts of an algorithm, for experiments. They exist only when the library is built with the CMake
 * option PARMCB_PROFILING (cmake -DPARMCB_PROFILING=ON); without it the library is exactly the one without them, and
 * this program only says so. The times of the phases (for example the search of the shortest cycle, and the update of
 * the support vectors), counters of operations, the time of every iteration, and information about the run and the
 * machine are written in a JSON file, the first argument, by default profile.json.
 */

#include <cstdlib>
#include <fstream>
#include <iostream>
#include <iterator>
#include <list>
#include <sstream>

#include <boost/graph/adjacency_list.hpp>

#include <parmcb/parmcb.hpp>
#include <parmcb/profile.hpp>

#include "common.hpp"

using namespace boost;

typedef adjacency_list<vecS, vecS, undirectedS, no_property, property<edge_weight_t, double>> Graph;
typedef graph_traits<Graph>::edge_descriptor Edge;

int main(int argc, char *argv[]) {
#ifdef PARMCB_PROFILING
    const char *filename = argc > 1 ? argv[1] : "profile.json";
    Graph graph = examples::random_graph<Graph>(300, 900, 8, 9);
    auto weight = get(edge_weight, graph);

    parmcb::profile::reset();
    parmcb::profile::set_info("graph", "random, 300 vertices, 900 edges");
    parmcb::profile::set_info("algorithm", "mcb_sva_iso_binary_search");

    std::list<std::list<Edge>> cycles;
    const double mcb_weight = parmcb::mcb_sva_iso_binary_search(graph, weight, std::back_inserter(cycles), 1e-6, 42);
    std::cout << "MCB weight " << mcb_weight << std::endl;

    // the measurements as a JSON file. For MPI use a different file for every process: parmcb::profile::write_rank().
    parmcb::profile::write(filename);
    std::ifstream in(filename);
    std::stringstream content;
    content << in.rdbuf();
    std::cout << "Written " << filename << " (" << content.str().size() << " bytes)" << std::endl;

    bool ok = examples::expect(content.str().find("phases") != std::string::npos, "the file has the phases");
    ok &= examples::expect(content.str().find("counters") != std::string::npos, "the file has the counters");
    return ok ? EXIT_SUCCESS : EXIT_FAILURE;
#else
    (void) argc;
    (void) argv;
    std::cout << "The library was built without PARMCB_PROFILING, there is nothing to measure." << std::endl;
    return EXIT_SUCCESS;
#endif
}
