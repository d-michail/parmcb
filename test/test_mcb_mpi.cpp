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

void fail_without_rank(const std::string &what) {
    failures++;
    std::cerr << "FAILED: " << what << std::endl;
}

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

double run_iso_bs(const Graph &g, const property_map<Graph, edge_weight_t>::type &w,
        std::back_insert_iterator<std::vector<Cycle>> out, mpi::communicator &world) {
    return parmcb::mcb_sva_iso_binary_search_mpi(g, w, out, world, 1e-9, 12345);
}
double run_iso_bs_tbb(const Graph &g, const property_map<Graph, edge_weight_t>::type &w,
        std::back_insert_iterator<std::vector<Cycle>> out, mpi::communicator &world) {
    return parmcb::mcb_sva_iso_binary_search_tbb_mpi(g, w, out, world, 1e-9, 12345);
}

const Entry algorithms[] = { { "iso binary search", run_iso_bs }, { "iso binary search tbb", run_iso_bs_tbb },
        { "signed graph", run_signed }, { "fvs trees", run_fvs }, { "fvs trees tbb", run_fvs_tbb }, {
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
    { "iso binary search", [](const Graph &g, const property_map<Graph, edge_weight_t>::type &w, Out o, Out c,
            mpi::communicator &world) { return parmcb::mcb_sva_iso_binary_search_certified_mpi(g, w, o, c, world, 1e-9, 12345); } },
    { "iso binary search tbb", [](const Graph &g, const property_map<Graph, edge_weight_t>::type &w, Out o, Out c,
            mpi::communicator &world) { return parmcb::mcb_sva_iso_binary_search_tbb_certified_mpi(g, w, o, c, world, 1e-9, 12345); } },
};

void check_same_weight(mpi::communicator &world, double w, const std::string &what);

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
        const std::string what = description + ", " + entry.name + ", " + std::to_string(world.size()) + " processes";
        // every process returns the weight, and not only the one which outputs the cycles
        check_same_weight(world, w, what);
        if (world.rank() != 0)
            continue;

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

/* all the processes return the same weight */
void check_same_weight(mpi::communicator &world, double w, const std::string &what) {
    double smallest = 0.0, largest = 0.0;
    mpi::all_reduce(world, w, smallest, mpi::minimum<double>());
    mpi::all_reduce(world, w, largest, mpi::maximum<double>());
    if (smallest != largest)
        fail(world, what + ": the processes return different weights");
}

/*
 * The binary search algorithm finds the same cycles with the processes of MPI as the sequential algorithm does with
 * the same seed, whatever the number of processes, also when there are more processes than vertices.
 */
void check_binary_search_like_sequential(mpi::communicator &world, Graph &g, const std::string &description) {
    auto weight = get(edge_weight, g);
    for (int threads = 0; threads < 2; threads++) {
        for (std::uint64_t seed : { 1, 99 }) {
            std::vector<Cycle> cycles;
            // the processes have different seeds, and the one of rank 0 is used
            const std::uint64_t my_seed = seed + static_cast<std::uint64_t>(world.rank());
            const double w = threads ? parmcb::mcb_sva_iso_binary_search_tbb_mpi(g, weight, std::back_inserter(cycles), world, 1e-6, my_seed)
                    : parmcb::mcb_sva_iso_binary_search_mpi(g, weight, std::back_inserter(cycles), world, 1e-6, my_seed);
            world.barrier();
            check_same_weight(world, w, description + ", binary search");
            if (world.rank() != 0) {
                if (!cycles.empty())
                    fail(world, description + ": output on a process which is not the root");
                continue;
            }
            std::vector<Cycle> sequential;
            const double expected = parmcb::mcb_sva_iso_binary_search(g, weight, std::back_inserter(sequential), 1e-6, seed);
            const std::string what = description + ", binary search" + (threads ? " tbb" : "") + ", "
                    + std::to_string(world.size()) + " processes, seed " + std::to_string(seed);
            if (w != expected)
                fail(world, what + ": weight " + std::to_string(w) + " instead of " + std::to_string(expected));
            if (cycles != sequential)
                fail(world, what + ": cycles differ from the ones of the sequential algorithm");
        }
    }
}

/*
 * The runs of the directed algorithm do not differ in weight except with a very small probability, so the choice of
 * the result among the ones of the processes is tested with results which are made up.
 */
void check_choice_of_the_run() {
    typedef std::vector<std::uint64_t> R;
    const std::size_t none = static_cast<std::size_t>(-1);
    auto choose = [](const std::vector<R> &packed, const std::vector<double> &weights) {
        return parmcb::detail::choose_best_run_result(packed, weights);
    };
    auto expect = [](std::size_t got, std::size_t wanted, const char *what) {
        if (got != wanted)
            fail_without_rank(std::string("choice of the run: ") + what);
    };
    // the lightest
    expect(choose({ R { 1, 0, 5 }, R { 1, 1, 6 }, R { 1, 2, 7 } }, { 9.0, 7.0, 8.0 }), 1, "the lightest wins");
    expect(choose({ R { 1, 0, 5 }, R { 1, 1, 6 }, R { 1, 2, 7 } }, { 7.0, 9.0, 8.0 }), 0, "the lightest wins, first");
    expect(choose({ R { 1, 0, 5 }, R { 1, 1, 6 }, R { 1, 2, 7 } }, { 8.0, 9.0, 7.0 }), 2, "the lightest wins, last");
    // the same weight: the first run, whatever the process
    expect(choose({ R { 1, 4, 5 }, R { 1, 1, 6 }, R { 1, 2, 7 } }, { 7.0, 7.0, 7.0 }), 1, "the first run wins a tie");
    expect(choose({ R { 1, 3, 5 }, R { 1, 5, 6 }, R { 1, 0, 7 } }, { 7.0, 7.0, 7.0 }), 2, "the first run wins a tie, last");
    expect(choose({ R { 1, 3, 5 }, R { 1, 1, 6 }, R { 1, 0, 7 } }, { 7.0, 8.0, 9.0 }), 0, "weight before the run number");
    // processes without a run
    expect(choose({ R { 1, 0, 5 }, R { 0, 0 }, R { 0, 0 } }, { 7.0, 0.0, 0.0 }), 0, "processes without a run");
    expect(choose({ R { 0, 0 }, R { 1, 1, 6 }, R { 0, 0 } }, { 0.0, 7.0, 0.0 }), 1, "only the second process has a run");
    expect(choose({ R { 0, 0 }, R { 0, 0 } }, { 0.0, 0.0 }), none, "no run");
    // a failed run, also if the others are fine and lighter
    expect(choose({ R { 1, 0, 5 }, R { 2, 0 } }, { 1.0, 0.0 }), none, "a failed run");
    expect(choose({ R { 2, 0 }, R { 1, 1, 6 } }, { 0.0, 1.0 }), none, "a failed run, first");
}

typedef property_map<Graph, edge_weight_t>::type WeightMap;
typedef std::function<double(const Graph &, const WeightMap &, std::size_t, Out, mpi::communicator &)> ApproxAlgorithm;

struct ApproxEntry {
    const char *name;
    ApproxAlgorithm algorithm;
};

/* the approximation algorithms with an MPI algorithm for the spanner, which output the cycles at rank 0 */
const ApproxEntry approx_algorithms[] = {
    { "signed graph", [](const Graph &g, const WeightMap &w, std::size_t k, Out o, mpi::communicator &world) {
        return parmcb::approx_mcb_sva_signed_tbb_mpi(g, w, k, o, world); } },
    { "fvs trees", [](const Graph &g, const WeightMap &w, std::size_t k, Out o, mpi::communicator &world) {
        return parmcb::approx_mcb_sva_fvs_trees_mpi(g, w, k, o, world); } },
    { "fvs trees tbb", [](const Graph &g, const WeightMap &w, std::size_t k, Out o, mpi::communicator &world) {
        return parmcb::approx_mcb_sva_fvs_trees_tbb_mpi(g, w, k, o, world); } },
    { "iso trees", [](const Graph &g, const WeightMap &w, std::size_t k, Out o, mpi::communicator &world) {
        return parmcb::approx_mcb_sva_iso_trees_mpi(g, w, k, o, world); } },
    { "iso trees tbb", [](const Graph &g, const WeightMap &w, std::size_t k, Out o, mpi::communicator &world) {
        return parmcb::approx_mcb_sva_iso_trees_tbb_mpi(g, w, k, o, world); } },
    { "iso binary search", [](const Graph &g, const WeightMap &w, std::size_t k, Out o, mpi::communicator &world) {
        return parmcb::approx_mcb_sva_iso_binary_search_mpi(g, w, k, o, world, 1e-9, 12345); } },
    { "iso binary search tbb", [](const Graph &g, const WeightMap &w, std::size_t k, Out o, mpi::communicator &world) {
        return parmcb::approx_mcb_sva_iso_binary_search_tbb_mpi(g, w, k, o, world, 1e-9, 12345); } },
};

/*
 * The approximation algorithms with the processes of MPI. The result is a cycle basis of weight between the minimum
 * and 2k-1 times the minimum, for the weight of the oracle, and for k=1 the minimum. All the processes return the weight
 * of the basis, which is the weight of its cycles. The graph may have loops and multiple edges.
 */
void check_approximation(mpi::communicator &world, Graph &g, double minimum, const std::string &description) {
    auto weight = get(edge_weight, g);
    for (std::size_t k : { 1, 2, 3 }) {
        for (const ApproxEntry &entry : approx_algorithms) {
            std::vector<Cycle> cycles;
            const double w = entry.algorithm(g, weight, k, std::back_inserter(cycles), world);
            world.barrier();
            const std::string what = description + ", approximation " + entry.name + ", k = " + std::to_string(k) + ", "
                    + std::to_string(world.size()) + " processes";
            check_same_weight(world, w, what);
            if (world.rank() != 0) {
                if (!cycles.empty())
                    fail(world, what + ": output on a process which is not the root");
                continue;
            }
            const double tolerance = 1e-9 * std::max(1.0, minimum);
            if (w < minimum - tolerance)
                fail(world, what + ": weight " + std::to_string(w) + " is less than the minimum " + std::to_string(minimum));
            if (w > (2.0 * k - 1.0) * minimum + tolerance)
                fail(world, what + ": weight " + std::to_string(w) + " is more than " + std::to_string(2 * k - 1)
                        + " times the minimum " + std::to_string(minimum));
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
    }
}

std::vector<std::set<Edge>> edge_sets(const std::vector<Cycle> &cycles) {
    std::vector<std::set<Edge>> result;
    for (const auto &c : cycles)
        result.emplace_back(c.begin(), c.end());
    return result;
}

/*
 * The approximation algorithms give the same weight as the sequential ones. With the binary search they also give the
 * same cycles with the same seed, whatever the number of processes. The order of the edges inside a cycle is the one
 * of a set of edges of the spanner, which depends on the memory, hence the cycles are compared as sets of edges.
 */
void check_approximation_like_sequential(mpi::communicator &world, Graph &g, const std::string &description) {
    auto weight = get(edge_weight, g);
    for (std::size_t k : { 1, 2, 4 }) {
        for (int threads = 0; threads < 2; threads++) {
            const std::uint64_t seed = 31;
            std::vector<Cycle> cycles, signed_cycles, trees_cycles;
            const std::uint64_t my_seed = seed + static_cast<std::uint64_t>(world.rank());
            const double w = threads ? parmcb::approx_mcb_sva_iso_binary_search_tbb_mpi(g, weight, k, std::back_inserter(cycles), world, 1e-6, my_seed)
                    : parmcb::approx_mcb_sva_iso_binary_search_mpi(g, weight, k, std::back_inserter(cycles), world, 1e-6, my_seed);
            const double ws = parmcb::approx_mcb_sva_signed_tbb_mpi(g, weight, k, std::back_inserter(signed_cycles), world);
            const double wt = threads ? parmcb::approx_mcb_sva_iso_trees_tbb_mpi(g, weight, k, std::back_inserter(trees_cycles), world)
                    : parmcb::approx_mcb_sva_iso_trees_mpi(g, weight, k, std::back_inserter(trees_cycles), world);
            world.barrier();
            const std::string what = description + ", k = " + std::to_string(k) + (threads ? ", tbb, " : ", ") + std::to_string(world.size())
                    + " processes";
            check_same_weight(world, w, what + ", binary search");
            if (world.rank() != 0)
                continue;
            std::vector<Cycle> sequential;
            const double expected = threads ? parmcb::approx_mcb_sva_iso_binary_search_tbb(g, weight, k, std::back_inserter(sequential), 1e-6, seed)
                    : parmcb::approx_mcb_sva_iso_binary_search(g, weight, k, std::back_inserter(sequential), 1e-6, seed);
            if (w != expected)
                fail(world, what + ": binary search weight " + std::to_string(w) + " instead of " + std::to_string(expected));
            if (edge_sets(cycles) != edge_sets(sequential))
                fail(world, what + ": binary search cycles differ from the ones of the sequential algorithm");
            // the weight of the other algorithms, which are minimum bases of the spanner
            std::vector<Cycle> sequential_signed, sequential_trees;
            const double es = parmcb::approx_mcb_sva_signed(g, weight, k, std::back_inserter(sequential_signed));
            const double et = parmcb::approx_mcb_sva_iso_trees(g, weight, k, std::back_inserter(sequential_trees));
            if (std::fabs(ws - es) > 1e-9 * std::max(1.0, es))
                fail(world, what + ": signed graph weight " + std::to_string(ws) + " instead of " + std::to_string(es));
            if (std::fabs(wt - et) > 1e-9 * std::max(1.0, et))
                fail(world, what + ": iso trees weight " + std::to_string(wt) + " instead of " + std::to_string(et));
            if (signed_cycles.size() != sequential_signed.size() || trees_cycles.size() != sequential_trees.size())
                fail(world, what + ": a different number of cycles");
        }
    }
}

typedef adjacency_list<vecS, vecS, directedS, no_property, property<edge_weight_t, double>> DiGraph;
typedef graph_traits<DiGraph>::edge_descriptor DiEdge;
typedef std::list<std::pair<DiEdge, int>> DiCycle;

/*
 * The directed binary search algorithm with the processes of MPI: the weight is the one of the oracle, the output is
 * a directed cycle basis, and it is the same as the one of the sequential algorithm with the same seed. With a large
 * error probability there is a single run, which is done by one process, and the others have none.
 */
void check_directed(mpi::communicator &world, std::size_t n, const std::vector<oracle::EdgeSpec> &specs,
        const std::string &description) {
    DiGraph g(n);
    for (const auto &e : specs)
        add_edge(e.s, e.t, e.w, g);
    auto weight = get(edge_weight, g);
    const double minimum = oracle::minimum_cycle_basis_weight(n, specs);
    for (int threads = 0; threads < 2; threads++) {
        for (double error : { 1e-9, 0.5 }) {
            const std::uint64_t seed = 7;
            std::vector<DiCycle> cycles;
            // the processes have different seeds, and the one of rank 0 is used
            const std::uint64_t my_seed = seed + static_cast<std::uint64_t>(world.rank());
            const double w = threads ? parmcb::mcb_sva_directed_iso_binary_search_tbb_mpi(g, weight, std::back_inserter(cycles), world, error, my_seed)
                    : parmcb::mcb_sva_directed_iso_binary_search_mpi(g, weight, std::back_inserter(cycles), world, error, my_seed);
            world.barrier();
            check_same_weight(world, w, description + ", directed binary search");
            if (world.rank() != 0) {
                if (!cycles.empty())
                    fail(world, description + ": output on a process which is not the root");
                continue;
            }
            const std::string what = description + ", directed binary search" + (threads ? " tbb" : "") + ", error "
                    + std::to_string(error) + ", " + std::to_string(world.size()) + " processes";
            std::vector<DiCycle> sequential;
            const double expected = parmcb::mcb_sva_directed_iso_binary_search(g, weight, std::back_inserter(sequential), error, seed);
            if (w != expected)
                fail(world, what + ": weight " + std::to_string(w) + " instead of " + std::to_string(expected));
            if (cycles != sequential)
                fail(world, what + ": cycles differ from the ones of the sequential algorithm");
            if (!parmcb::is_directed_cycle_basis(g, cycles))
                fail(world, what + ": not a directed cycle basis");
            double sum = 0.0;
            for (const auto &c : cycles)
                for (const auto &e : c)
                    sum += std::abs(e.second) * get(edge_weight, g, e.first);
            if (std::fabs(sum - w) > 1e-9 * std::max(1.0, w))
                fail(world, what + ": reported weight differs from the weight of the cycles");
            // with the large error the basis may not be minimum, but never lighter than the minimum
            if (error < 0.1 ? std::fabs(w - minimum) > 1e-9 * std::max(1.0, minimum) : w < minimum - 1e-9)
                fail(world, what + ": weight " + std::to_string(w) + " and the minimum is " + std::to_string(minimum));
        }
    }
}

/*
 * The 2-approximation with landmarks and the processes of MPI: a cycle basis of weight between the minimum and twice the
 * minimum, whatever the landmarks are and the number of processes, which is the same on all the processes. The graph has
 * no loops and no multiple edges. The cycles of the same weight may be chosen differently than by the sequential
 * algorithm, hence only the guarantee is checked, and that the weight is the one of the cycles.
 */
void check_landmark(mpi::communicator &world, Graph &g, double minimum, const std::string &description,
        std::uint64_t seed) {
    auto weight = get(edge_weight, g);
    for (std::size_t landmarks : { 0, 1, 2, 5 }) {
        for (int threads = 0; threads < 2; threads++) {
            std::vector<Cycle> cycles;
            // only the seed of the root is used
            const std::uint64_t my_seed = seed + static_cast<std::uint64_t>(world.rank());
            const double w = threads ? parmcb::approx2_mcb_sva_landmark_trees_tbb_mpi(g, weight, std::back_inserter(cycles), world, my_seed, landmarks)
                    : parmcb::approx2_mcb_sva_landmark_trees_mpi(g, weight, std::back_inserter(cycles), world, my_seed, landmarks);
            world.barrier();
            const std::string what = description + ", landmarks " + std::to_string(landmarks) + (threads ? " tbb, " : ", ")
                    + std::to_string(world.size()) + " processes";
            check_same_weight(world, w, what);
            if (world.rank() != 0) {
                if (!cycles.empty())
                    fail(world, what + ": output on a process which is not the root");
                continue;
            }
            const double tolerance = 1e-9 * std::max(1.0, minimum);
            if (w < minimum - tolerance)
                fail(world, what + ": weight " + std::to_string(w) + " is less than the minimum " + std::to_string(minimum));
            if (w > 2.0 * minimum + tolerance)
                fail(world, what + ": weight " + std::to_string(w) + " is more than twice the minimum " + std::to_string(minimum));
            if (cycles.size() != dimension_of(g))
                fail(world, what + ": " + std::to_string(cycles.size()) + " cycles instead of " + std::to_string(dimension_of(g)));
            else if (!parmcb::is_undirected_cycle_basis(g, cycles))
                fail(world, what + ": not a cycle basis");
            double sum = 0.0;
            for (const auto &c : cycles) {
                std::set<Edge> distinct(c.begin(), c.end());
                if (distinct.size() != c.size() || !parmcb::is_cycle(g, c))
                    fail(world, what + ": not a simple cycle");
                for (const auto &e : c)
                    sum += get(edge_weight, g, e);
            }
            if (std::fabs(sum - w) > 1e-9 * std::max(1.0, w))
                fail(world, what + ": reported weight differs from the weight of the cycles");
        }
    }
}

/*
 * The directed approximation algorithm with the processes of MPI: a directed cycle basis of weight between the minimum
 * and 2k-1 times the minimum, which is the one of the sequential algorithm with the same seed, whatever the number of
 * processes. The graphs have loops, parallel and antiparallel edges.
 */
void check_directed_approximation(mpi::communicator &world, std::size_t n, const std::vector<oracle::EdgeSpec> &specs,
        const std::string &description) {
    DiGraph g(n);
    for (const auto &e : specs)
        add_edge(e.s, e.t, e.w, g);
    auto weight = get(edge_weight, g);
    const double minimum = oracle::minimum_cycle_basis_weight(n, specs);
    for (std::size_t k : { 1, 2, 3 }) {
        for (int threads = 0; threads < 2; threads++) {
            const std::uint64_t seed = 17;
            std::vector<DiCycle> cycles;
            const std::uint64_t my_seed = seed + static_cast<std::uint64_t>(world.rank());
            const double w = threads ? parmcb::approx_mcb_sva_directed_iso_binary_search_tbb_mpi(g, weight, k, std::back_inserter(cycles), world, 1e-9, my_seed)
                    : parmcb::approx_mcb_sva_directed_iso_binary_search_mpi(g, weight, k, std::back_inserter(cycles), world, 1e-9, my_seed);
            world.barrier();
            const std::string what = description + ", directed approximation" + (threads ? " tbb" : "") + ", k = "
                    + std::to_string(k) + ", " + std::to_string(world.size()) + " processes";
            check_same_weight(world, w, what);
            if (world.rank() != 0) {
                if (!cycles.empty())
                    fail(world, what + ": output on a process which is not the root");
                continue;
            }
            std::vector<DiCycle> sequential;
            const double expected = threads ? parmcb::approx_mcb_sva_directed_iso_binary_search_tbb(g, weight, k, std::back_inserter(sequential), 1e-9, seed)
                    : parmcb::approx_mcb_sva_directed_iso_binary_search(g, weight, k, std::back_inserter(sequential), 1e-9, seed);
            if (w != expected)
                fail(world, what + ": weight " + std::to_string(w) + " instead of " + std::to_string(expected));
            if (cycles != sequential)
                fail(world, what + ": cycles differ from the ones of the sequential algorithm");
            if (!parmcb::is_directed_cycle_basis(g, cycles))
                fail(world, what + ": not a directed cycle basis");
            double sum = 0.0;
            for (const auto &c : cycles)
                for (const auto &e : c)
                    sum += std::abs(e.second) * get(edge_weight, g, e.first);
            if (std::fabs(sum - w) > 1e-9 * std::max(1.0, w))
                fail(world, what + ": reported weight differs from the weight of the cycles");
            const double tolerance = 1e-9 * std::max(1.0, minimum);
            if (w < minimum - tolerance || w > (2.0 * k - 1.0) * minimum + tolerance)
                fail(world, what + ": weight " + std::to_string(w) + " and the minimum is " + std::to_string(minimum));
        }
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

    check_choice_of_the_run();

    // the approximation algorithms with a spanner: small graphs with loops and multiple edges, compared with the oracle
    for (int max_weight : { 1, 5 }) {
        std::mt19937 rng(5000 + max_weight);
        for (int it = 0; it < 8; it++) {
            const std::size_t n = 3 + rng() % 7;
            auto specs = oracle::random_edges(rng, n, n + 1 + rng() % 9, it % 2 == 0, max_weight);
            Graph g = build(specs, n);
            check_approximation(world, g, oracle::minimum_cycle_basis_weight_gf2(n, specs),
                    "approximation graph " + std::to_string(it) + " max weight " + std::to_string(max_weight));
        }
    }
    // larger graphs, the same weight and cycles as the sequential algorithms
    for (int max_weight : { 3, 20 }) {
        std::mt19937 rng(6000 + max_weight);
        for (int it = 0; it < 2; it++) {
            const std::size_t n = 70 + rng() % 70;
            auto specs = oracle::random_edges(rng, n, 2 * n + rng() % n, true, max_weight);
            Graph g = build(specs, n);
            check_approximation_like_sequential(world, g, "graph with " + std::to_string(n) + " vertices");
        }
    }
    {
        // graphs whose spanner has no cycle or has no edge outside, with more processes than edges outside
        std::vector<oracle::EdgeSpec> path;
        for (std::size_t i = 0; i + 1 < 6; i++)
            path.push_back(oracle::EdgeSpec { i, i + 1, 1.0 });
        Graph path_graph = build(path, 6);
        check_approximation(world, path_graph, 0.0, "a path");
        std::vector<oracle::EdgeSpec> cycle = path;
        cycle.push_back(oracle::EdgeSpec { 5, 0, 2.0 });
        Graph cycle_graph = build(cycle, 6);
        check_approximation(world, cycle_graph, 7.0, "a cycle");
        check_approximation_like_sequential(world, cycle_graph, "a cycle");
        std::vector<oracle::EdgeSpec> loops_and_parallel = cycle;
        loops_and_parallel.push_back(oracle::EdgeSpec { 2, 2, 4.0 });
        loops_and_parallel.push_back(oracle::EdgeSpec { 1, 2, 3.0 });
        loops_and_parallel.push_back(oracle::EdgeSpec { 1, 2, 5.0 });
        Graph multigraph = build(loops_and_parallel, 8);
        check_approximation(world, multigraph, oracle::minimum_cycle_basis_weight_gf2(8, loops_and_parallel),
                "a graph with a loop and parallel edges, and isolated vertices");
        std::vector<oracle::EdgeSpec> no_edges;
        Graph empty = build(no_edges, 4);
        check_approximation(world, empty, 0.0, "a graph without edges");
    }

    // the 2-approximation with landmarks: small simple graphs against the oracle, with ties and distinct weights
    for (int max_weight : { 1, 6 }) {
        std::mt19937 rng(8000 + max_weight);
        for (int it = 0; it < 10; it++) {
            const std::size_t n = 4 + rng() % 7;
            auto specs = oracle::random_edges(rng, n, n + 1 + rng() % 9, true, max_weight);
            Graph g = build(specs, n);
            check_landmark(world, g, oracle::minimum_cycle_basis_weight_gf2(n, specs),
                    "landmark graph " + std::to_string(it) + " max weight " + std::to_string(max_weight), 100 + it);
        }
    }
    {
        // graphs for which the cycles of the closed walks of the landmarks are needed to span the cycle space
        struct Case {
            std::size_t n;
            std::uint64_t seed;
            std::vector<oracle::EdgeSpec> edges;
        };
        const std::vector<Case> cases = {
            { 9, 153, { {1,6,1}, {0,8,1}, {1,7,1}, {4,8,1}, {5,3,1}, {3,8,1}, {7,0,1}, {0,1,1}, {2,6,1}, {6,5,1}, {6,7,1} } },
            { 7, 3724, { {3,0,7}, {6,0,6}, {3,5,9}, {1,4,7}, {2,3,1}, {1,2,1}, {5,6,9}, {1,5,4}, {1,0,1}, {6,2,6}, {5,4,2}, {6,1,8}, {6,3,8}, {0,2,8} } },
            { 9, 486, { {2,6,1}, {4,3,1}, {1,4,1}, {5,8,1}, {4,0,1}, {7,0,1}, {2,7,1}, {2,1,1}, {8,6,1}, {8,2,1}, {5,6,1} } },
        };
        for (const auto &c : cases) {
            Graph g = build(c.edges, c.n);
            check_landmark(world, g, oracle::minimum_cycle_basis_weight_gf2(c.n, c.edges), "landmark closed walks graph", c.seed);
        }
        // a tree, a triangle, an edgeless graph, and a disconnected graph, with more processes than candidates
        std::vector<oracle::EdgeSpec> path = { {0,1,1}, {1,2,1}, {2,3,1} };
        Graph tree = build(path, 4);
        check_landmark(world, tree, 0.0, "landmark tree", 3);
        std::vector<oracle::EdgeSpec> triangle = { {0,1,1}, {1,2,2}, {2,0,4} };
        Graph triangle_graph = build(triangle, 3);
        check_landmark(world, triangle_graph, 7.0, "landmark triangle", 3);
        std::vector<oracle::EdgeSpec> none;
        Graph empty = build(none, 5);
        check_landmark(world, empty, 0.0, "landmark edgeless graph", 3);
        std::vector<oracle::EdgeSpec> two = { {0,1,1}, {1,2,1}, {2,0,1}, {4,5,2}, {5,6,2}, {6,7,2}, {7,4,2}, {4,6,3} };
        Graph disconnected = build(two, 9);
        check_landmark(world, disconnected, oracle::minimum_cycle_basis_weight_gf2(9, two), "landmark disconnected graph", 3);
    }
    // larger graphs, against the exact weight of the same algorithms of the library
    {
        std::mt19937 rng(8100);
        for (int it = 0; it < 3; it++) {
            const std::size_t n = 60 + rng() % 40;
            auto specs = oracle::random_edges(rng, n, 2 * n + rng() % n, true, it == 0 ? 1 : 30);
            Graph g = build(specs, n);
            std::vector<Cycle> exact;
            const double minimum = parmcb::mcb_sva_horton_trees(g, get(edge_weight, g), std::back_inserter(exact));
            check_landmark(world, g, minimum, "landmark graph with " + std::to_string(n) + " vertices", 200 + it);
        }
    }

    // the directed approximation algorithm against the oracle and the sequential algorithm
    for (int max_weight : { 2, 7 }) {
        std::mt19937 rng(7000 + max_weight);
        for (int it = 0; it < 8; it++) {
            const std::size_t n = 3 + rng() % 5;
            auto specs = oracle::random_edges(rng, n, n + rng() % 9, it % 3 == 0, max_weight);
            check_directed_approximation(world, n, specs, "directed graph " + std::to_string(it) + " max weight "
                    + std::to_string(max_weight));
        }
    }

    // the binary search algorithm gives the same cycles as the sequential one: small graphs, with fewer vertices than
    // processes for some numbers of them, larger graphs, and graphs which are not connected
    for (int max_weight : { 1, 4 }) {
        std::mt19937 rng(3000 + max_weight);
        for (int it = 0; it < 12; it++) {
            const std::size_t n = 3 + rng() % 8;
            auto specs = oracle::random_edges(rng, n, n + rng() % 8, true, max_weight);
            Graph g = build(specs, n);
            check_binary_search_like_sequential(world, g, "small graph " + std::to_string(it));
        }
        for (int it = 0; it < 3; it++) {
            const std::size_t n = 80 + rng() % 120;
            auto specs = oracle::random_edges(rng, n, 2 * n + rng() % n, true, max_weight);
            Graph g = build(specs, n);
            check_binary_search_like_sequential(world, g, "graph with " + std::to_string(n) + " vertices");
        }
    }
    {
        // two triangles and an isolated vertex, and a vertex of degree one on a cycle
        std::vector<oracle::EdgeSpec> specs = { { 0, 1, 1.0 }, { 1, 2, 2.0 }, { 2, 0, 1.0 }, { 3, 4, 1.0 },
                { 4, 5, 1.0 }, { 5, 3, 3.0 }, { 6, 0, 1.0 } };
        Graph g = build(specs, 8);
        check_graph(world, g, 9.0, "disconnected graph");
        check_binary_search_like_sequential(world, g, "disconnected graph");
    }

    // directed graphs, with loops, parallel and antiparallel edges, against the oracle
    for (int max_weight : { 2, 6 }) {
        std::mt19937 rng(4000 + max_weight);
        for (int it = 0; it < 12; it++) {
            const std::size_t n = 3 + rng() % 5;
            auto specs = oracle::random_edges(rng, n, n + rng() % 8, it % 3 == 0, max_weight);
            check_directed(world, n, specs, "directed graph " + std::to_string(it) + " max weight "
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
