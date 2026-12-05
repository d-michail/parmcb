//    Copyright (C) Dimitrios Michail 2019 - 2026.
// Distributed under the Boost Software License, Version 1.0.
//    (See accompanying file LICENSE_1_0.txt or copy at
//          https://www.boost.org/LICENSE_1_0.txt)

/*
 * Tests of the MPI algorithms. This is a program for mpirun, which CMake runs with several numbers of processes. Every
 * process builds the same random graphs from the same seeds, and calls every algorithm, as all the processes must
 * take part. The process of rank 0 holds the result, and checks it:
 *
 * - the weight is the weight of a brute force enumeration of all the cycles (small graphs) or the weight of
 *   the sequential algorithm (larger graphs). All the algorithms must give a minimum basis.
 * - the output is a cycle basis of the graph, of the right dimension.
 * - the weight is the weight of the cycles output.
 *
 * The exit code is not zero on all the processes if any check fails.
 */

#include <algorithm>
#include <cmath>
#include <iostream>
#include <iterator>
#include <list>
#include <random>
#include <set>
#include <string>
#include <vector>

#include <boost/graph/adjacency_list.hpp>
#include <boost/mpi/collectives.hpp>
#include <boost/mpi/communicator.hpp>
#include <boost/mpi/environment.hpp>

#include <parmcb/parmcb.hpp>
#include <parmcb/mpi/parmcb.hpp>
#include <parmcb/parmcb_sva_signed.hpp>
#include <parmcb/verify.hpp>
#include <parmcb/verify_minimum.hpp>
#include <functional>

#include "directed_oracle.hpp"

using namespace boost;
typedef adjacency_list<vecS, vecS, undirectedS, no_property, property<edge_weight_t, double>> Graph;
typedef graph_traits<Graph>::edge_descriptor Edge;
typedef std::list<Edge> Cycle;

namespace {

int failures = 0;

void fail(const mpi::communicator &world, const std::string &what) {
    failures++;
    if (world.rank() == 0)
        std::cerr << "FAILED: " << what << std::endl;
}

Graph build(const std::vector<oracle::EdgeSpec> &specs, std::size_t n) {
    Graph g(n);
    for (const auto &e : specs)
        add_edge(e.s, e.t, e.w, g);
    return g;
}

typedef double (*Algorithm)(const Graph&, const property_map<Graph, edge_weight_t>::type&, std::back_insert_iterator<std::vector<Cycle>>,
        mpi::communicator&);

struct Entry {
    const char *name;
    Algorithm algorithm;
};

double run_signed(const Graph &g, const property_map<Graph, edge_weight_t>::type &w,
        std::back_insert_iterator<std::vector<Cycle>> out, mpi::communicator &world) {
    return parmcb::mcb_sva_signed_tbb_mpi(g, w, out, world);
}
double run_fvs(const Graph &g, const property_map<Graph, edge_weight_t>::type &w,
        std::back_insert_iterator<std::vector<Cycle>> out, mpi::communicator &world) {
    return parmcb::mcb_sva_fvs_trees_mpi(g, w, out, world);
}
double run_fvs_tbb(const Graph &g, const property_map<Graph, edge_weight_t>::type &w,
        std::back_insert_iterator<std::vector<Cycle>> out, mpi::communicator &world) {
    return parmcb::mcb_sva_fvs_trees_tbb_mpi(g, w, out, world);
}
double run_iso(const Graph &g, const property_map<Graph, edge_weight_t>::type &w,
        std::back_insert_iterator<std::vector<Cycle>> out, mpi::communicator &world) {
    return parmcb::mcb_sva_iso_trees_mpi(g, w, out, world);
}
double run_iso_tbb(const Graph &g, const property_map<Graph, edge_weight_t>::type &w,
        std::back_insert_iterator<std::vector<Cycle>> out, mpi::communicator &world) {
    return parmcb::mcb_sva_iso_trees_tbb_mpi(g, w, out, world);
}

double run_horton(const Graph &g, const property_map<Graph, edge_weight_t>::type &w,
        std::back_insert_iterator<std::vector<Cycle>> out, mpi::communicator &world) {
    return parmcb::mcb_sva_horton_trees_mpi(g, w, out, world);
}
double run_horton_tbb(const Graph &g, const property_map<Graph, edge_weight_t>::type &w,
        std::back_insert_iterator<std::vector<Cycle>> out, mpi::communicator &world) {
    return parmcb::mcb_sva_horton_trees_tbb_mpi(g, w, out, world);
}

const Entry algorithms[] = { { "signed graph", run_signed }, { "fvs trees", run_fvs }, { "fvs trees tbb", run_fvs_tbb }, {
        "iso trees", run_iso }, { "iso trees tbb", run_iso_tbb }, { "horton trees", run_horton }, {
        "horton trees tbb", run_horton_tbb } };

std::size_t dimension_of(const Graph &g) {
    std::vector<std::size_t> component(num_vertices(g));
    return num_edges(g) - num_vertices(g) + connected_components(g, &component[0]);
}

typedef std::back_insert_iterator<std::vector<Cycle>> Out;
typedef std::function<double(const Graph &, const property_map<Graph, edge_weight_t>::type &, Out, Out, mpi::communicator &)>
        CertifiedAlgorithm;

struct CertifiedEntry {
    const char *name;
    CertifiedAlgorithm algorithm;
};

/* the algorithms which output the certificate of optimality, with the cycles and the certificate on rank 0 */
const CertifiedEntry certified_algorithms[] = {
    { "signed graph", [](const Graph &g, const property_map<Graph, edge_weight_t>::type &w, Out o, Out c,
            mpi::communicator &world) { return parmcb::mcb_sva_signed_tbb_certified_mpi(g, w, o, c, world); } },
    { "fvs trees", [](const Graph &g, const property_map<Graph, edge_weight_t>::type &w, Out o, Out c,
            mpi::communicator &world) { return parmcb::mcb_sva_fvs_trees_certified_mpi(g, w, o, c, world); } },
    { "fvs trees tbb", [](const Graph &g, const property_map<Graph, edge_weight_t>::type &w, Out o, Out c,
            mpi::communicator &world) { return parmcb::mcb_sva_fvs_trees_tbb_certified_mpi(g, w, o, c, world); } },
    { "iso trees", [](const Graph &g, const property_map<Graph, edge_weight_t>::type &w, Out o, Out c,
            mpi::communicator &world) { return parmcb::mcb_sva_iso_trees_certified_mpi(g, w, o, c, world); } },
    { "horton trees tbb", [](const Graph &g, const property_map<Graph, edge_weight_t>::type &w, Out o, Out c,
            mpi::communicator &world) { return parmcb::mcb_sva_horton_trees_tbb_certified_mpi(g, w, o, c, world); } },
};

/*
 * Run all the algorithms on a graph and check the results on rank 0.
 */
void check_graph(mpi::communicator &world, Graph &g, double expected, const std::string &description) {
    auto weight = get(edge_weight, g);
    for (const Entry &entry : algorithms) {
        std::vector<Cycle> cycles;
        const double w = entry.algorithm(g, weight, std::back_inserter(cycles), world);
        // all the processes must be finished with this algorithm before the next one starts
        world.barrier();
        if (world.rank() != 0)
            continue;

        const std::string what = description + ", " + entry.name + ", " + std::to_string(world.size()) + " processes";
        if (std::fabs(w - expected) > 1e-9 * std::max(1.0, expected))
            fail(world, what + ": weight " + std::to_string(w) + " instead of " + std::to_string(expected));
        if (cycles.size() != dimension_of(g))
            fail(world, what + ": " + std::to_string(cycles.size()) + " cycles instead of " + std::to_string(dimension_of(g)));
        else if (!parmcb::is_undirected_cycle_basis(g, cycles))
            fail(world, what + ": not a cycle basis");
        double sum = 0.0;
        for (const auto &c : cycles)
            for (const auto &e : c)
                sum += get(edge_weight, g, e);
        if (std::fabs(sum - w) > 1e-9 * std::max(1.0, w))
            fail(world, what + ": reported weight differs from the weight of the cycles");
    }

    // the certificates are output by rank 0 only, and prove that the basis has minimum weight
    for (const CertifiedEntry &entry : certified_algorithms) {
        std::vector<Cycle> cycles, certificate;
        const double w = entry.algorithm(g, weight, std::back_inserter(cycles), std::back_inserter(certificate), world);
        world.barrier();
        const std::string what = description + ", certified " + entry.name + ", " + std::to_string(world.size())
                + " processes";
        if (world.rank() != 0) {
            if (!certificate.empty() || !cycles.empty())
                fail(world, what + ": output on a process which is not the root");
            continue;
        }
        if (std::fabs(w - expected) > 1e-9 * std::max(1.0, expected))
            fail(world, what + ": weight " + std::to_string(w) + " instead of " + std::to_string(expected));
        auto result = parmcb::check_minimum_cycle_basis(g, weight, cycles, certificate);
        if (!result.valid)
            fail(world, what + ": certificate rejected: " + result.reason);
    }
}

} // namespace

int main(int argc, char *argv[]) {
    mpi::environment env(argc, argv);
    mpi::communicator world;

    // small graphs, compared with the weight of a brute force enumeration. Many ties.
    for (int max_weight : { 2, 5 }) {
        std::mt19937 rng(1000 + max_weight);
        for (int it = 0; it < 25; it++) {
            const std::size_t n = 4 + rng() % 6;
            auto specs = oracle::random_edges(rng, n, n + 2 + rng() % 8, true, max_weight);
            Graph g = build(specs, n);
            check_graph(world, g, oracle::minimum_cycle_basis_weight_gf2(n, specs),
                    "small graph " + std::to_string(it) + " max weight " + std::to_string(max_weight));
        }
    }

    // larger graphs, compared with the sequential algorithm. These have more cycles than processes in all the phases,
    // and signed edges which are fewer and more than the vertices.
    for (int max_weight : { 3, 30 }) {
        std::mt19937 rng(2000 + max_weight);
        for (int it = 0; it < 4; it++) {
            const std::size_t n = 60 + rng() % 120;
            auto specs = oracle::random_edges(rng, n, 2 * n + rng() % (2 * n), true, max_weight);
            Graph g = build(specs, n);
            auto weight = get(edge_weight, g);
            std::vector<Cycle> sequential;
            const double expected = parmcb::mcb_sva_signed(g, weight, std::back_inserter(sequential));
            check_graph(world, g, expected,
                    "graph " + std::to_string(it) + " with " + std::to_string(n) + " vertices, max weight "
                            + std::to_string(max_weight));
        }
    }

    // a tree, which has no cycles, and a graph which is one cycle
    {
        std::vector<oracle::EdgeSpec> path;
        for (std::size_t i = 0; i + 1 < 6; i++)
            path.push_back(oracle::EdgeSpec { i, i + 1, 1.0 });
        Graph path_graph = build(path, 6);
        check_graph(world, path_graph, 0.0, "a path");
        std::vector<oracle::EdgeSpec> cycle = path;
        cycle.push_back(oracle::EdgeSpec { 5, 0, 2.0 });
        Graph cycle_graph = build(cycle, 6);
        check_graph(world, cycle_graph, 7.0, "a cycle");
    }

    // the processes must agree on the result
    int all_failures = 0;
    mpi::all_reduce(world, failures, all_failures, std::plus<int>());
    if (world.rank() == 0)
        std::cout << (all_failures == 0 ? "MPI tests passed" : "MPI tests FAILED") << " with " << world.size()
                << " processes" << std::endl;
    return all_failures == 0 ? 0 : 1;
}
