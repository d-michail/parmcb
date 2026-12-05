//    Copyright (C) Dimitrios Michail 2019 - 2026.
// Distributed under the Boost Software License, Version 1.0.
//    (See accompanying file LICENSE_1_0.txt or copy at
//          https://www.boost.org/LICENSE_1_0.txt)

#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"

#include <list>
#include <random>
#include <set>
#include <string>
#include <vector>

#include <boost/graph/adjacency_list.hpp>

#include <parmcb/parmcb.hpp>
#include <parmcb/parmcb_approx_sva_directed.hpp>
#include <parmcb/parmcb_approx_sva_signed_unweighted.hpp>
#include <parmcb/parmcb_sva_directed.hpp>
#include <parmcb/parmcb_sva_signed_unweighted.hpp>
#include <parmcb/profile.hpp>

using namespace boost;

typedef adjacency_list<vecS, vecS, undirectedS, no_property, property<edge_weight_t, double>> Graph;
typedef adjacency_list<vecS, vecS, bidirectionalS, no_property, property<edge_weight_t, double>> Digraph;

template<class G>
static G random_connected(std::mt19937 &rng, std::size_t n, std::size_t extra) {
    G g(n);
    std::set<std::pair<std::size_t, std::size_t>> used;
    for (std::size_t v = 1; v < n; v++) {
        std::size_t u = rng() % v;
        used.insert({ u, v });
        add_edge(u, v, double(1 + rng() % 9), g);
    }
    for (std::size_t i = 0; i < extra; i++) {
        std::size_t a = rng() % n, b = rng() % n;
        if (a == b || !used.insert({ std::min(a, b), std::max(a, b) }).second)
            continue;
        add_edge(a, b, double(1 + rng() % 9), g);
    }
    return g;
}

/*
 * The weight of the basis is the same with and without the macros. That is also what is checked when the library is
 * built without the measurements, where the macros must be plain statements.
 */
TEST_CASE("the macros are statements, also when they are disabled") {
    PARMCB_PROFILE_RESET();
    if (true)
        PARMCB_COUNT(COUNTER_SEARCHES, 1);
    else
        PARMCB_COUNT(COUNTER_SEARCHES, 2);
    PARMCB_INFO("key", "value");
    {
        PARMCB_PHASE(p, PHASE_SETUP);
        PARMCB_PHASE_END(p);
    }
    PARMCB_ITERATION();
    CHECK(true);
}

#ifdef PARMCB_PROFILING

static bool balanced(const std::string &s) {
    int curly = 0, square = 0;
    bool in_string = false;
    for (std::size_t i = 0; i < s.size(); i++) {
        char c = s[i];
        if (in_string) {
            if (c == '\\')
                i++;
            else if (c == '"')
                in_string = false;
            continue;
        }
        if (c == '"')
            in_string = true;
        else if (c == '{')
            curly++;
        else if (c == '}')
            curly--;
        else if (c == '[')
            square++;
        else if (c == ']')
            square--;
        if (curly < 0 || square < 0)
            return false;
    }
    return curly == 0 && square == 0 && !in_string;
}

namespace p = parmcb::profile;

TEST_CASE("phases, counters and iterations of the signed graph algorithm") {
    std::mt19937 rng(1);
    Graph g = random_connected<Graph>(rng, 40, 60);
    const std::size_t csd = num_edges(g) - num_vertices(g) + 1;

    p::reset();
    std::list<std::list<graph_traits<Graph>::edge_descriptor>> cycles;
    const double w = parmcb::mcb_sva_signed(g, get(edge_weight, g), std::back_inserter(cycles));
    auto &r = p::Recorder::instance();

    CHECK(cycles.size() == csd);
    CHECK(r.counter(p::COUNTER_ITERATIONS) == csd);
    CHECK(r.iterations_recorded() == csd);
    CHECK(r.counter(p::COUNTER_SEARCHES) >= csd);
    CHECK(r.counter(p::COUNTER_FRONTIER_SCANS) > 0);
    CHECK(r.counter(p::COUNTER_ARCS_SCANNED) >= r.counter(p::COUNTER_FRONTIER_SCANS));
    CHECK(r.counter(p::COUNTER_QUEUE_PUSHES) > 0);
    CHECK(r.calls(p::PHASE_TOTAL) == 1);
    CHECK(r.calls(p::PHASE_SEARCH) == csd);
    CHECK(r.calls(p::PHASE_SUPPORT_UPDATE) == csd);
    CHECK(r.calls(p::PHASE_OUTPUT) == csd);
    // the phases do not overlap, so they cannot add up to more than the total
    const double parts = r.seconds(p::PHASE_INDEX) + r.seconds(p::PHASE_SETUP) + r.seconds(p::PHASE_HEURISTIC)
            + r.seconds(p::PHASE_SEARCH) + r.seconds(p::PHASE_SUPPORT_UPDATE) + r.seconds(p::PHASE_OUTPUT);
    CHECK(parts <= r.seconds(p::PHASE_TOTAL) * 1.001 + 1e-6);
    CHECK(r.seconds(p::PHASE_SEARCH) > 0.0);

    // with the measurements the result is the same as the one of the exact algorithm without them reset
    p::reset();
    std::list<std::list<graph_traits<Graph>::edge_descriptor>> cycles2;
    CHECK(parmcb::mcb_sva_signed(g, get(edge_weight, g), std::back_inserter(cycles2)) == w);
}

TEST_CASE("the measurements of two runs are independent, and reset clears them") {
    std::mt19937 rng(2);
    Graph g = random_connected<Graph>(rng, 30, 40);
    std::list<std::list<graph_traits<Graph>::edge_descriptor>> cycles;
    p::reset();
    parmcb::mcb_sva_signed(g, get(edge_weight, g), std::back_inserter(cycles));
    const auto first = p::Recorder::instance().counter(p::COUNTER_ARCS_SCANNED);
    CHECK(first > 0);
    p::reset();
    CHECK(p::Recorder::instance().counter(p::COUNTER_ARCS_SCANNED) == 0);
    CHECK(p::Recorder::instance().iterations_recorded() == 0);
    CHECK(p::Recorder::instance().seconds(p::PHASE_TOTAL) == 0.0);
    cycles.clear();
    parmcb::mcb_sva_signed(g, get(edge_weight, g), std::back_inserter(cycles));
    CHECK(p::Recorder::instance().counter(p::COUNTER_ARCS_SCANNED) == first); // the sequential run is deterministic
}

TEST_CASE("the algorithms with trees measure the trees and the candidate cycles") {
    std::mt19937 rng(3);
    Graph g = random_connected<Graph>(rng, 40, 60);
    const std::size_t csd = num_edges(g) - num_vertices(g) + 1;
    auto &r = p::Recorder::instance();

    p::reset();
    std::list<std::list<graph_traits<Graph>::edge_descriptor>> cycles;
    parmcb::mcb_sva_iso_trees(g, get(edge_weight, g), std::back_inserter(cycles));
    CHECK(r.counter(p::COUNTER_ITERATIONS) == csd);
    CHECK(r.counter(p::COUNTER_TREES_BUILT) == num_vertices(g));
    CHECK(r.counter(p::COUNTER_CANDIDATES) > 0);
    CHECK(r.counter(p::COUNTER_CANDIDATES_SCANNED) > 0);
    CHECK(r.counter(p::COUNTER_CANDIDATES_SCANNED) <= r.counter(p::COUNTER_CANDIDATES) * csd);
    CHECK(r.calls(p::PHASE_PARITY_UPDATE) == csd);
    CHECK(r.calls(p::PHASE_CANDIDATE_SCAN) == csd);
    // the two parts of the search are inside the search
    CHECK(r.seconds(p::PHASE_PARITY_UPDATE) + r.seconds(p::PHASE_CANDIDATE_SCAN) <= r.seconds(p::PHASE_SEARCH) * 1.001 + 1e-6);
    CHECK(r.counter(p::COUNTER_SUPPORT_UPDATES) > 0);

    p::reset();
    cycles.clear();
    parmcb::mcb_sva_fvs_trees(g, get(edge_weight, g), std::back_inserter(cycles));
    CHECK(r.counter(p::COUNTER_ITERATIONS) == csd);
    CHECK(r.counter(p::COUNTER_TREES_BUILT) > 0);
    CHECK(r.counter(p::COUNTER_TREES_BUILT) <= num_vertices(g));
}

#ifdef PARMCB_HAVE_TBB
TEST_CASE("the parallel algorithms count the same operations that do not depend on the schedule") {
    std::mt19937 rng(4);
    Graph g = random_connected<Graph>(rng, 60, 90);
    const std::size_t csd = num_edges(g) - num_vertices(g) + 1;
    auto &r = p::Recorder::instance();

    p::reset();
    std::list<std::list<graph_traits<Graph>::edge_descriptor>> a, b;
    const double w1 = parmcb::mcb_sva_iso_trees(g, get(edge_weight, g), std::back_inserter(a));
    const auto trees1 = r.counter(p::COUNTER_TREES_BUILT);
    const auto cand1 = r.counter(p::COUNTER_CANDIDATES);
    p::reset();
    const double w2 = parmcb::mcb_sva_iso_trees_tbb(g, get(edge_weight, g), std::back_inserter(b));
    CHECK(w1 == w2);
    CHECK(r.counter(p::COUNTER_ITERATIONS) == csd);
    CHECK(r.counter(p::COUNTER_TREES_BUILT) == trees1);
    CHECK(r.counter(p::COUNTER_CANDIDATES) == cand1);
    CHECK(r.calls(p::PHASE_TOTAL) == 1);

    p::reset();
    a.clear();
    b.clear();
    parmcb::mcb_sva_signed(g, get(edge_weight, g), std::back_inserter(a));
    parmcb::mcb_sva_signed_tbb(g, get(edge_weight, g), std::back_inserter(b));
    CHECK(r.counter(p::COUNTER_ITERATIONS) == 2 * csd);
    CHECK(r.calls(p::PHASE_TOTAL) == 2);
}
#endif

TEST_CASE("the directed and the unweighted algorithms are measured") {
    std::mt19937 rng(5);
    Digraph d(30);
    for (std::size_t v = 1; v < 30; v++)
        add_edge(rng() % v, v, double(1 + rng() % 5), d);
    for (std::size_t i = 0; i < 40; i++) {
        std::size_t a = rng() % 30, b = rng() % 30;
        if (a != b)
            add_edge(a, b, double(1 + rng() % 5), d);
    }
    const std::size_t csd = num_edges(d) - num_vertices(d) + 1;
    auto &r = p::Recorder::instance();

    p::reset();
    std::list<std::list<std::pair<graph_traits<Digraph>::edge_descriptor, int>>> cycles;
    parmcb::mcb_sva_directed(d, get(edge_weight, d), std::back_inserter(cycles), 0.1, 1);
    CHECK(r.calls(p::PHASE_TOTAL) == 1);
    CHECK(r.counter(p::COUNTER_ITERATIONS) >= csd); // one pass for every repetition of the randomized algorithm
    CHECK(r.counter(p::COUNTER_ITERATIONS) % csd == 0);
    CHECK(r.counter(p::COUNTER_SEARCHES) > 0);
    CHECK(r.counter(p::COUNTER_ARCS_SCANNED) > 0);
    CHECK(r.calls(p::PHASE_SEARCH) == r.counter(p::COUNTER_ITERATIONS));

    Graph g = random_connected<Graph>(rng, 50, 80);
    const std::size_t csd2 = num_edges(g) - num_vertices(g) + 1;
    p::reset();
    std::list<std::list<graph_traits<Graph>::edge_descriptor>> ucycles;
    parmcb::mcb_sva_signed_unweighted(g, std::back_inserter(ucycles));
    CHECK(r.counter(p::COUNTER_ITERATIONS) == csd2);
    CHECK(r.counter(p::COUNTER_SEARCHES) >= csd2);
    CHECK(r.counter(p::COUNTER_ARCS_SCANNED) > 0);
}

#ifdef PARMCB_PROFILING
/*
 * The approximation algorithms measure the construction of the spanner, the exact algorithm on the spanner and the
 * cycles of the edges which are not in the spanner, in all the variants.
 */
template<class Counts>
static void check_spanner_measurements(const Counts &, std::size_t edges, bool exact_expected) {
    auto &r = p::Recorder::instance();
    CHECK(r.calls(p::PHASE_APPROX_TOTAL) == 1);
    CHECK(r.calls(p::PHASE_SPANNER_BUILD) == 1);
    CHECK(r.calls(p::PHASE_SPANNER_EXTEND) == 1);
    CHECK(r.calls(p::PHASE_SPANNER_EXACT) == (exact_expected ? 1u : 0u));
    CHECK(r.counter(p::COUNTER_SPANNER_EDGES) + r.counter(p::COUNTER_NON_SPANNER_EDGES) == edges);
    CHECK(r.counter(p::COUNTER_HOP_CHECKS) == edges); // the graphs have no loops
    CHECK(r.counter(p::COUNTER_EXTEND_SEARCHES) == r.counter(p::COUNTER_NON_SPANNER_EDGES));
    // the three parts do not overlap and are inside the whole algorithm, except for the spanner construction
    // which in the undirected algorithm is done before the whole algorithm is timed
    const double inside = r.seconds(p::PHASE_SPANNER_EXACT) + r.seconds(p::PHASE_SPANNER_EXTEND);
    CHECK(inside <= r.seconds(p::PHASE_APPROX_TOTAL) * 1.001 + 1e-6);
    CHECK(r.seconds(p::PHASE_SPANNER_BUILD) > 0.0);
    CHECK(r.seconds(p::PHASE_SPANNER_EXTEND) > 0.0);
}

TEST_CASE("the approximation algorithms measure the spanner") {
    std::mt19937 rng(8);
    Graph g = random_connected<Graph>(rng, 60, 200);
    const std::size_t m = num_edges(g);
    auto &r = p::Recorder::instance();

    for (std::size_t k : { 1u, 2u, 3u }) {
        INFO("k = " << k);
        // undirected signed graph algorithm
        p::reset();
        std::list<std::list<graph_traits<Graph>::edge_descriptor>> cycles;
        const double w = parmcb::approx_mcb_sva_signed(g, get(edge_weight, g), k, std::back_inserter(cycles));
        check_spanner_measurements(0, m, true);
        CHECK(cycles.size() == m - num_vertices(g) + 1);
        if (k == 1)
            CHECK(r.counter(p::COUNTER_NON_SPANNER_EDGES) == 0);
        else
            CHECK(r.counter(p::COUNTER_NON_SPANNER_EDGES) > 0);

        // the same result without a reset in between is only more measurements
        p::reset();
        std::list<std::list<graph_traits<Graph>::edge_descriptor>> cycles2;
        CHECK(parmcb::approx_mcb_sva_signed(g, get(edge_weight, g), k, std::back_inserter(cycles2)) == w);

        // the algorithms with trees
        p::reset();
        std::list<std::list<graph_traits<Graph>::edge_descriptor>> c3;
        parmcb::approx_mcb_sva_fvs_trees(g, get(edge_weight, g), k, std::back_inserter(c3));
        check_spanner_measurements(0, m, true);

        // unweighted
        p::reset();
        std::list<std::list<graph_traits<Graph>::edge_descriptor>> c4;
        parmcb::approx_mcb_sva_signed_unweighted(g, k, std::back_inserter(c4));
        check_spanner_measurements(0, m, true);

        // directed
        Digraph d(50);
        for (std::size_t v = 1; v < 50; v++)
            add_edge(rng() % v, v, double(1 + rng() % 5), d);
        std::set<std::pair<std::size_t, std::size_t>> used;
        std::size_t added = 0;
        while (added < 120) {
            std::size_t a = rng() % 50, b = rng() % 50;
            if (a == b || !used.insert({ a, b }).second)
                continue;
            add_edge(a, b, double(1 + rng() % 5), d);
            added++;
        }
        p::reset();
        std::list<std::list<std::pair<graph_traits<Digraph>::edge_descriptor, int>>> c5;
        parmcb::approx_mcb_sva_directed(d, get(edge_weight, d), k, std::back_inserter(c5), 0.1, 1);
        check_spanner_measurements(0, num_edges(d), true);
    }
}

#ifdef PARMCB_HAVE_TBB
TEST_CASE("the parallel approximation algorithms count the same spanner operations") {
    std::mt19937 rng(9);
    Graph g = random_connected<Graph>(rng, 60, 200);
    auto &r = p::Recorder::instance();
    p::reset();
    std::list<std::list<graph_traits<Graph>::edge_descriptor>> a, b;
    parmcb::approx_mcb_sva_signed(g, get(edge_weight, g), 2, std::back_inserter(a));
    const auto spanner = r.counter(p::COUNTER_SPANNER_EDGES);
    const auto extend = r.counter(p::COUNTER_EXTEND_SEARCHES);
    p::reset();
    parmcb::approx_mcb_sva_signed_tbb(g, get(edge_weight, g), 2, std::back_inserter(b));
    CHECK(r.counter(p::COUNTER_SPANNER_EDGES) == spanner);
    CHECK(r.counter(p::COUNTER_EXTEND_SEARCHES) == extend);
    check_spanner_measurements(0, num_edges(g), true);
}
#endif
#endif

TEST_CASE("json output") {
    std::mt19937 rng(6);
    Graph g = random_connected<Graph>(rng, 25, 30);
    const std::size_t csd = num_edges(g) - num_vertices(g) + 1;
    p::reset();
    p::set_info("graph", "a \"quoted\" name\\with\nspecial\tcharacters");
    p::set_info("vertices", 25);
    std::list<std::list<graph_traits<Graph>::edge_descriptor>> cycles;
    parmcb::mcb_sva_signed(g, get(edge_weight, g), std::back_inserter(cycles));

    const std::string json = p::Recorder::instance().to_json();
    CHECK(balanced(json));
    for (const char *key : { "\"format\": \"parmcb-profile-1\"", "\"environment\"", "\"compiler\"", "\"allowed_cpus\"",
            "\"hardware_concurrency\"", "\"git_commit\"", "\"build_flags\"", "\"phases\"", "\"counters\"",
            "\"iteration_columns\"", "\"iteration_seconds\"", "\"search\"", "\"arcs_scanned\"", "\"vertices\": \"25\"" }) {
        INFO("missing " << key);
        CHECK(json.find(key) != std::string::npos);
    }
    // the special characters are escaped, so no raw newline or tab is inside a string
    CHECK(json.find("a \\\"quoted\\\" name\\\\with\\nspecial\\tcharacters") != std::string::npos);
    // one row per iteration
    std::size_t rows = 0;
    const std::size_t at = json.find("\"iteration_seconds\"");
    for (std::size_t i = json.find("[", json.find("[", at) + 1); i != std::string::npos; i = json.find("[", i + 1))
        rows++;
    CHECK(rows == csd);
    CHECK(balanced(p::Recorder::instance().to_json(false)));
    CHECK(p::Recorder::instance().to_json(false).find("iteration_seconds") == std::string::npos);

    const std::string file = "test_profile_output.json";
    CHECK(p::write(file));
    CHECK(p::write_rank(file, 3));
    CHECK(!p::write("/nonexistent-directory/profile.json"));
}

#else

TEST_CASE("without the measurements the algorithms work as before") {
    std::mt19937 rng(7);
    Graph g = random_connected<Graph>(rng, 30, 40);
    std::list<std::list<graph_traits<Graph>::edge_descriptor>> cycles;
    parmcb::mcb_sva_signed(g, get(edge_weight, g), std::back_inserter(cycles));
    CHECK(cycles.size() == num_edges(g) - num_vertices(g) + 1);
}

#endif
