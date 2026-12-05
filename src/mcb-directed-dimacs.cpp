//    Copyright (C) Dimitrios Michail 2019 - 2026.
// Distributed under the Boost Software License, Version 1.0.
//    (See accompanying file LICENSE_1_0.txt or copy at
//          https://www.boost.org/LICENSE_1_0.txt)

#include <cstdio>
#include <cstdlib>
#include <iostream>
#include <list>
#include <string>
#include <utility>

#include <boost/graph/adjacency_list.hpp>
#include <boost/program_options.hpp>
#include <boost/property_map/property_map.hpp>
#include <boost/timer/timer.hpp>
#include <boost/thread.hpp>

#include <parmcb/config.hpp>
#include <parmcb/parmcb_dir_sva_signed.hpp>
#include <parmcb/parmcb_sva_directed.hpp>
#include <parmcb/util.hpp>
#include <parmcb/verify.hpp>

#ifdef PARMCB_HAVE_TBB
#include <tbb/global_control.h>
#endif

using namespace boost;
namespace po = boost::program_options;

#define USAGE "Computes the minimum cycle basis of a weighted directed graph given in DIMACS format."

int main(int argc, char *argv[]) {
    po::variables_map vm;
    try {
        po::options_description desc("Options");
        desc.add_options()
            ("help,h", "Print help message")
            ("input-file", po::value<std::string>()->required(), "Input file (DIMACS format)")
            ("pairs", po::bool_switch()->default_value(false),
                    "Use first and second shortest paths, instead of Dijkstra on a graph with p levels per vertex")
            ("error", po::value<double>()->default_value(0.375), "Acceptable error probability, in (0,1)")
            ("seed", po::value<std::uint64_t>(), "Seed of the random number generator")
            ("parallel", po::bool_switch()->default_value(false), "Use parallel execution (TBB)")
            ("cores", po::value<int>(), "Number of cores to use when running in parallel, 0 means all")
            ("printcycles", po::bool_switch()->default_value(false), "Print the cycles of the basis")
            ("verify", po::bool_switch()->default_value(false), "Verify that the result is a cycle basis")
            ("verbose", po::bool_switch()->default_value(false), "Print timing information");
        po::positional_options_description positional;
        positional.add("input-file", 1);

        po::store(po::command_line_parser(argc, argv).options(desc).positional(positional).run(), vm);
        if (vm.count("help")) {
            std::cout << USAGE << std::endl << std::endl << desc << std::endl;
            return EXIT_SUCCESS;
        }
        po::notify(vm);
    } catch (const po::error &ex) {
        std::cerr << "Invalid arguments: " << ex.what() << std::endl;
        return EXIT_FAILURE;
    }

    typedef adjacency_list<vecS, vecS, directedS, no_property, property<edge_weight_t, double> > graph_t;
    typedef graph_traits<graph_t>::edge_descriptor edge_descriptor;

    graph_t graph;
    FILE *fp = fopen(vm["input-file"].as<std::string>().c_str(), "r");
    if (fp == NULL) {
        std::cerr << "Failed to open input file." << std::endl;
        return EXIT_FAILURE;
    }
    parmcb::read_dimacs_from_file(fp, graph);
    fclose(fp);

    if (parmcb::has_non_positive_weights(graph, get(boost::edge_weight, graph))) {
        std::cerr << "Graph has negative or zero weight edges, aborting.." << std::endl;
        return EXIT_FAILURE;
    }

    std::cout << "Graph has " << num_vertices(graph) << " vertices" << std::endl;
    std::cout << "Graph has " << num_edges(graph) << " edges" << std::endl;

    const double error = vm["error"].as<double>();
    const std::uint64_t seed = vm.count("seed") ? vm["seed"].as<std::uint64_t>() : std::random_device { }();

    const bool parallel = vm["parallel"].as<bool>();
#ifdef PARMCB_HAVE_TBB
    std::size_t cores = vm.count("cores") ? static_cast<std::size_t>(vm["cores"].as<int>()) : 0;
    if (cores == 0) {
        cores = boost::thread::hardware_concurrency();
    }
    // must stay alive while the algorithm runs
    tbb::global_control concurrency_limit(tbb::global_control::max_allowed_parallelism, cores);
    if (parallel) {
        std::cout << "Using cores: " << cores << std::endl;
    }
#else
    if (parallel) {
        std::cerr << "TBB not supported, bailing out." << std::endl;
        return EXIT_FAILURE;
    }
#endif

    boost::timer::cpu_timer timer;

    std::list<std::list<std::pair<edge_descriptor, int>>> cycles;
    double mcb_weight;
    try {
        if (vm["pairs"].as<bool>()) {
            std::cout << "Using MCB_DIR_SVA_SIGNED (first and second shortest paths)" << std::endl;
#ifdef PARMCB_HAVE_TBB
            if (parallel) {
                mcb_weight = parmcb::mcb_dir_sva_signed_monte_carlo_tbb(graph, get(boost::edge_weight, graph),
                        std::back_inserter(cycles), error, seed);
            } else
#endif
            mcb_weight = parmcb::mcb_dir_sva_signed_monte_carlo(graph, get(boost::edge_weight, graph),
                    std::back_inserter(cycles), error, seed);
        } else {
            std::cout << "Using MCB_SVA_DIRECTED (levels graph)" << std::endl;
#ifdef PARMCB_HAVE_TBB
            if (parallel) {
                mcb_weight = parmcb::mcb_sva_directed_tbb(graph, get(boost::edge_weight, graph),
                        std::back_inserter(cycles), error, seed);
            } else
#endif
            mcb_weight = parmcb::mcb_sva_directed(graph, get(boost::edge_weight, graph), std::back_inserter(cycles),
                    error, seed);
        }
    } catch (const std::exception &ex) {
        std::cerr << "Failed: " << ex.what() << std::endl;
        return EXIT_FAILURE;
    }

    timer.stop();

    std::cout << "MCB weight = " << mcb_weight << std::endl;

    if (vm["printcycles"].as<bool>()) {
        std::cout << "MCB cycles" << std::endl;
        for (const auto &cycle : cycles) {
            for (const auto &e : cycle) {
                std::cout << (e.second < 0 ? "-" : "+") << source(e.first, graph) + 1 << "->"
                        << target(e.first, graph) + 1 << " ";
            }
            std::cout << std::endl;
        }
    }

    if (vm["verify"].as<bool>()) {
        if (!parmcb::is_directed_cycle_basis(graph, cycles)) {
            std::cerr << "Verification FAILED: result is not a cycle basis" << std::endl;
            return EXIT_FAILURE;
        }
        std::cout << "Verification passed: result is a cycle basis" << std::endl;
    }

    if (vm["verbose"].as<bool>()) {
        std::cout << "time:" << timer.format();
    }

    return EXIT_SUCCESS;
}
