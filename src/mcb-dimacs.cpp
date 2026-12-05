//    Copyright (C) Dimitrios Michail 2019 - 2026.
// Distributed under the Boost Software License, Version 1.0.
//    (See accompanying file LICENSE_1_0.txt or copy at
//          https://www.boost.org/LICENSE_1_0.txt)

#include <iostream>
#include <fstream>
#include <map>
#include <list>
#include <random>
#include <cstdint>

#include <boost/config.hpp>
#include <boost/graph/graph_traits.hpp>
#include <boost/graph/adjacency_list.hpp>
#include <boost/property_map/property_map.hpp>
#include <boost/program_options.hpp>
#include <boost/timer/timer.hpp>
#include <boost/thread.hpp>

#include <parmcb/config.hpp>
#include <parmcb/parmcb.hpp>
#include <parmcb/parmcb_sva_signed_unweighted.hpp>
#include <parmcb/wrappers.hpp>
#include <parmcb/profile.hpp>
#include <parmcb/util.hpp>

using namespace boost;
namespace po = boost::program_options;

#define USAGE "Computes the minimum cycle basis of a weighted undirected graph given in DIMACS format. Use --unweighted for graphs where all edges have the same length."


template<typename Graph, typename WeightMap, typename CycleOutputIterator>
auto create_algo(const po::variables_map& vm) {
    return [=](const Graph& graph, const WeightMap& weight_map, CycleOutputIterator out) -> typename boost::property_traits<WeightMap>::value_type {

        double mcb_weight;

        if (vm["signed"].as<bool>()) {
            if (vm["parallel"].as<bool>()) {
    #ifdef PARMCB_HAVE_TBB
                std::cout << "Using MCB_SVA_SIGNED_TBB" << std::endl;
                mcb_weight = parmcb::mcb_sva_signed_tbb(graph, weight_map, out);
    #else
                std::cerr << "TBB not supported, bailing out." << std::endl;
    #endif
            } else {
                std::cout << "Using MCB_SVA_SIGNED" << std::endl;
                mcb_weight = parmcb::mcb_sva_signed(graph, weight_map, out);
            }
        } else if (vm["isobinarysearch"].as<bool>()) {
            const double error = vm["error"].as<double>();
            const std::uint64_t seed = vm["seed"].as<std::uint64_t>() != 0 ? vm["seed"].as<std::uint64_t>() : std::random_device { }();
            const std::size_t combinations = vm["combinations"].as<std::size_t>();
            if (vm["parallel"].as<bool>()) {
    #ifdef PARMCB_HAVE_TBB
                std::cout << "Using MCB_SVA_ISO_BINARY_SEARCH_TBB" << std::endl;
                mcb_weight = parmcb::mcb_sva_iso_binary_search_tbb(graph, weight_map, out, error, seed, 16, combinations);
    #else
                std::cerr << "TBB not supported, bailing out." << std::endl;
    #endif
            } else {
                std::cout << "Using MCB_SVA_ISO_BINARY_SEARCH" << std::endl;
                mcb_weight = parmcb::mcb_sva_iso_binary_search(graph, weight_map, out, error, seed, 16, combinations);
            }
        } else if (vm["landmarktrees"].as<bool>()) {
            // the 2-approximation with landmarks
            const std::uint64_t seed = vm["seed"].as<std::uint64_t>() != 0 ? vm["seed"].as<std::uint64_t>() : std::random_device { }();
            const std::size_t landmarks = vm["landmarks"].as<std::size_t>();
            if (vm["parallel"].as<bool>()) {
    #ifdef PARMCB_HAVE_TBB
                std::cout << "Using APPROX2_MCB_SVA_LANDMARK_TREES_TBB (a 2-approximation)" << std::endl;
                mcb_weight = parmcb::approx2_mcb_sva_landmark_trees_tbb(graph, weight_map, out, seed, landmarks);
    #else
                std::cerr << "TBB not supported, bailing out." << std::endl;
    #endif
            } else {
                std::cout << "Using APPROX2_MCB_SVA_LANDMARK_TREES (a 2-approximation)" << std::endl;
                mcb_weight = parmcb::approx2_mcb_sva_landmark_trees(graph, weight_map, out, seed, landmarks);
            }
        } else if (vm["hortontrees"].as<bool>()) {
            if (vm["parallel"].as<bool>()) {
    #ifdef PARMCB_HAVE_TBB
                std::cout << "Using MCB_SVA_HORTON_TREES_TBB" << std::endl;
                mcb_weight = parmcb::mcb_sva_horton_trees_tbb(graph, weight_map, out);
    #else
                std::cerr << "TBB not supported, bailing out." << std::endl;
    #endif
            } else {
                std::cout << "Using MCB_SVA_HORTON_TREES" << std::endl;
                mcb_weight = parmcb::mcb_sva_horton_trees(graph, weight_map, out);
            }
        } else if (vm["fvstrees"].as<bool>()) {
            if (vm["parallel"].as<bool>()) {
    #ifdef PARMCB_HAVE_TBB
                std::cout << "Using MCB_SVA_FVS_TREES_TBB" << std::endl;
                mcb_weight = parmcb::mcb_sva_fvs_trees_tbb(graph, weight_map, out);
    #else
                std::cerr << "TBB not supported, bailing out." << std::endl;
    #endif
            } else {
                std::cout << "Using MCB_SVA_FVS_TREES" << std::endl;
                mcb_weight = parmcb::mcb_sva_fvs_trees(graph, weight_map, out);
            }
        } else {
            if (vm["parallel"].as<bool>()) {
    #ifdef PARMCB_HAVE_TBB
                std::cout << "Using MCB_SVA_ISO_TREES_TBB" << std::endl;
                mcb_weight = parmcb::mcb_sva_iso_trees_tbb(graph, weight_map, out);
    #else
                std::cerr << "TBB not supported, bailing out." << std::endl;
    #endif
            } else {
                std::cout << "Using MCB_SVA_ISO_TREES" << std::endl;
                mcb_weight = parmcb::mcb_sva_iso_trees(graph, weight_map, out);
            }
        }        

        return mcb_weight;
    };
}




int main(int argc, char *argv[]) {

    po::variables_map vm;
    try {
        po::options_description desc(USAGE);
        // @formatter:off
        desc.add_options()
                ("help,h", "Help")
                ("verbose,v", po::value<bool>()->default_value(false)->implicit_value(true), "Verbose")
                ("unweighted", po::value<bool>()->default_value(false)->implicit_value(true), "Ignore the weights of the file and use length one for every edge, with an algorithm which is much faster for unweighted graphs. Supports multiple edges and self-loops. The other algorithm options are ignored")
                ("signed", po::value<bool>()->default_value(true), "Use the signed graph algorithm")
                ("fvstrees", po::value<bool>()->default_value(false), "Use cycles collection from feedback vertex set trees")
                ("isotrees", po::value<bool>()->default_value(false), "Use isometric cycles collection")
                ("hortontrees", po::value<bool>()->default_value(false), "Use the cycles collection of Horton, which has the trees of all the vertices")
                ("landmarktrees", po::value<bool>()->default_value(false), "Compute a basis of weight at most twice the minimum with the cycles of landmark vertices")
                ("landmarks", po::value<std::size_t>()->default_value(0), "Number of landmarks of the landmark algorithm, zero for the sample of the paper")
                ("isobinarysearch", po::value<bool>()->default_value(false), "Use the randomized algorithm which searches the isometric cycles with a binary search")
                ("error", po::value<double>()->default_value(1e-6), "Error probability of the binary search algorithm")
                ("seed", po::value<std::uint64_t>()->default_value(0), "Seed of the binary search and of the landmark algorithms, zero for a random one")
                ("combinations", po::value<std::size_t>()->default_value(0), "Random combinations per node of the binary search algorithm, zero to choose from the error probability")
                ("parallel,p", po::value<bool>()->default_value(true), "Use parallelization")
                ("printcycles", po::value<bool>()->default_value(false)->implicit_value(true), "Print cycles")
                ("cores", po::value<int>()->default_value(0), "Number of cores")
#ifdef PARMCB_PROFILING
                ("profile", po::value<std::string>(), "Write the measurements of the phases and the operations to this JSON file")
#endif
                ("input-file,I",po::value<std::string>(), "Input filename");
        // @formatter:on
        po::positional_options_description pos_desc;
        pos_desc.add("input-file", 1);
        po::command_line_parser parser { argc, argv };
        parser.options(desc).positional(pos_desc).allow_unregistered();
        po::parsed_options parsed_options = parser.run();
        po::store(parsed_options, vm);

        if (vm.count("help")) {
            std::cout << desc << std::endl;
            return EXIT_SUCCESS;
        }
        po::notify(vm);

        if (!vm.count("input-file")) {
            std::cerr << "Input file missing. See usage by calling with -h ." << std::endl;
            exit(EXIT_FAILURE);
        }

    } catch (const po::error &ex) {
        std::cerr << "Invalid arguments:" << ex.what() << std::endl;
        return EXIT_FAILURE;
    }

    typedef adjacency_list<vecS, vecS, undirectedS, no_property, property<edge_weight_t, double> > graph_t;
    typedef graph_traits<graph_t>::edge_descriptor edge_descriptor;

    // create graph
    graph_t graph;
    FILE *fp = fopen(vm["input-file"].as<std::string>().c_str(), "r");
    if (fp == NULL) {
        std::cerr << "Failed to open input file." << std::endl;
        exit(EXIT_FAILURE);
    }
    parmcb::read_dimacs_from_file(fp, graph);
    fclose(fp);

    const bool unweighted = vm["unweighted"].as<bool>();
    if (!unweighted && parmcb::has_non_positive_weights(graph, get(boost::edge_weight, graph))) {
        std::cerr << "Graph has negative or zero weight edges, aborting.." << std::endl;
        return EXIT_FAILURE;
    }

    std::cout << "Graph has " << num_vertices(graph) << " vertices" << std::endl;
    std::cout << "Graph has " << num_edges(graph) << " edges" << std::endl;
    std::cout << std::flush;

#ifdef PARMCB_HAVE_TBB
    if (vm.count("cores") && vm["parallel"].as<bool>()) {
    	std::size_t cores = vm["cores"].as<int>();
        if (cores == 0) {
            // all cores, which is the default of TBB
            cores = boost::thread::hardware_concurrency();
        } else {
            parmcb::set_global_tbb_concurrency(cores);
        }
        if (vm["verbose"].as<bool>()) {
            std::cout << "Using cores: " << cores << std::endl;
        }
    }
#endif

#ifdef PARMCB_PROFILING
    if (vm.count("profile")) {
        parmcb::profile::reset();
        parmcb::profile::set_command_line(argc, argv);
        parmcb::profile::set_info("vertices", static_cast<std::uint64_t>(num_vertices(graph)));
        parmcb::profile::set_info("edges", static_cast<std::uint64_t>(num_edges(graph)));
    }
#endif
    boost::timer::cpu_timer timer;

    std::list<std::list<edge_descriptor>> cycles;

    double mcb_weight;
    if (unweighted) {
        if (vm["parallel"].as<bool>()) {
#ifdef PARMCB_HAVE_TBB
            std::cout << "Using MCB_SVA_SIGNED_UNWEIGHTED_TBB" << std::endl;
            mcb_weight = parmcb::mcb_sva_signed_unweighted_tbb(graph, std::back_inserter(cycles));
#else
            std::cerr << "TBB not supported, bailing out." << std::endl;
            return EXIT_FAILURE;
#endif
        } else {
            std::cout << "Using MCB_SVA_SIGNED_UNWEIGHTED" << std::endl;
            mcb_weight = parmcb::mcb_sva_signed_unweighted(graph, std::back_inserter(cycles));
        }
    } else {
        typedef typename boost::property_traits<decltype(get(edge_weight, graph))>::value_type weight_type;
        typedef std::function<weight_type(const graph_t&, const decltype(get(edge_weight, graph))&, std::back_insert_iterator<std::list<std::list<edge_descriptor>>>)> algo_type;
        algo_type algo;
        algo = create_algo<graph_t, decltype(get(edge_weight, graph)), std::back_insert_iterator<std::list<std::list<edge_descriptor>>>>(vm);

        bool enable_wrapper = false;
        if (parmcb::has_multiple_edges(graph)) {
            std::cout << "Graph has multiple edges, enabling support.." << std::endl;
            enable_wrapper = true;
        }
        if (parmcb::has_loops(graph)) {
            std::cout << "Graph has self loops, enabling support.." << std::endl;
            enable_wrapper = true;
        }    

        if (enable_wrapper) { 
            if (vm["parallel"].as<bool>()) {
                #ifdef PARMCB_HAVE_TBB
                    algo = parmcb::add_multiple_edges_and_self_loops_support<graph_t, decltype(get(edge_weight, graph)), std::back_insert_iterator<std::list<std::list<edge_descriptor>>>>(algo);
                #else
                    std::cerr << "TBB not supported, bailing out." << std::endl;
                    exit(1);
                #endif
            } else {
                algo = parmcb::add_multiple_edges_and_self_loops_support<graph_t, decltype(get(edge_weight, graph)), std::back_insert_iterator<std::list<std::list<edge_descriptor>>>>(algo);
            }        
        }

        mcb_weight = algo(graph, get(boost::edge_weight, graph), std::back_inserter(cycles));
    }

    timer.stop();
#ifdef PARMCB_PROFILING
    if (vm.count("profile") && !parmcb::profile::write(vm["profile"].as<std::string>())) {
        std::cerr << "Cannot write the profile file." << std::endl;
        return EXIT_FAILURE;
    }
#endif

    std::cout << "MCB weight = " << mcb_weight << std::endl;

    if (vm["printcycles"].as<bool>()) {
        std::cout << "MCB cycles" << std::endl;
        for (auto it = cycles.begin(); it != cycles.end(); it++) {
            auto cycle = *it;

            for (auto eit = cycle.begin(); eit != cycle.end(); eit++) {
                std::cout << *eit << " ";
            }
            std::cout << std::endl;

            assert(parmcb::is_cycle(graph, cycle));
        }
    }

    if (vm["verbose"].as<bool>()) {
        std::cout << "time:" << timer.format();
    }

    return EXIT_SUCCESS;
}

