//    Copyright (C) Dimitrios Michail 2019 - 2026.
// Distributed under the Boost Software License, Version 1.0.
//    (See accompanying file LICENSE_1_0.txt or copy at
//          https://www.boost.org/LICENSE_1_0.txt)

#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <iterator>
#include <limits>
#include <list>
#include <map>
#include <random>
#include <set>
#include <stdexcept>
#include <vector>

#include <boost/graph/adjacency_list.hpp>
#include <boost/property_map/property_map.hpp>

#include <parmcb/parmcb.hpp>
#include <parmcb/zero_weights.hpp>

#include "directed_oracle.hpp"

using namespace boost;
typedef adjacency_list<vecS, vecS, undirectedS, no_property, property<edge_weight_t, double> > UGraph;
typedef adjacency_list<vecS, vecS, directedS, no_property, property<edge_weight_t, double> > DiGraph;
typedef graph_traits<UGraph>::edge_descriptor UEdge;
typedef graph_traits<DiGraph>::edge_descriptor DiEdge;
typedef std::list<UEdge> UCycle;
typedef std::list<std::pair<DiEdge, int>> DiCycle;

/*
 * The undirected algorithms, which need graphs without self loops and parallel edges
 */
struct Signed {
    template<class G, class WM, class Out>
    static double run(const G &g, const WM &wm, Out out) {
        return parmcb::mcb_sva_signed(g, wm, out);
    }
};
struct FvsTrees {
    template<class G, class WM, class Out>
    static double run(const G &g, const WM &wm, Out out) {
        return parmcb::mcb_sva_fvs_trees(g, wm, out);
    }
};
struct IsoTrees {
    template<class G, class WM, class Out>
    static double run(const G &g, const WM &wm, Out out) {
        return parmcb::mcb_sva_iso_trees(g, wm, out);
    }
};
struct HortonTrees {
    template<class G, class WM, class Out>
    static double run(const G &g, const WM &wm, Out out) {
        return parmcb::mcb_sva_horton_trees(g, wm, out);
    }
};
struct IsoBinarySearch {
    template<class G, class WM, class Out>
    static double run(const G &g, const WM &wm, Out out) {
        return parmcb::mcb_sva_iso_binary_search(g, wm, out, 1e-9, 42);
    }
};
#ifdef PARMCB_HAVE_TBB
struct SignedTbb {
    template<class G, class WM, class Out>
    static double run(const G &g, const WM &wm, Out out) {
        return parmcb::mcb_sva_signed_tbb(g, wm, out);
    }
};
struct FvsTreesTbb {
    template<class G, class WM, class Out>
    static double run(const G &g, const WM &wm, Out out) {
        return parmcb::mcb_sva_fvs_trees_tbb(g, wm, out);
    }
};
struct IsoBinarySearchTbb {
    template<class G, class WM, class Out>
    static double run(const G &g, const WM &wm, Out out) {
        return parmcb::mcb_sva_iso_binary_search_tbb(g, wm, out, 1e-9, 42);
    }
};
#define UNDIRECTED_ALGORITHMS Signed, FvsTrees, IsoTrees, HortonTrees, IsoBinarySearch, SignedTbb, FvsTreesTbb, IsoBinarySearchTbb
#else
#define UNDIRECTED_ALGORITHMS Signed, FvsTrees, IsoTrees, HortonTrees, IsoBinarySearch
#endif

/*
 * The directed algorithms
 */
struct LevelGraph {
    template<class G, class WM, class Out>
    static double run(const G &g, const WM &wm, Out out) {
        return parmcb::mcb_sva_directed(g, wm, out, 1e-9, 7);
    }
};
struct PairPaths {
    template<class G, class WM, class Out>
    static double run(const G &g, const WM &wm, Out out) {
        return parmcb::mcb_dir_sva_signed_monte_carlo(g, wm, out, 1e-9, 7);
    }
};
struct DirectedIsoBinarySearch {
    template<class G, class WM, class Out>
    static double run(const G &g, const WM &wm, Out out) {
        return parmcb::mcb_sva_directed_iso_binary_search(g, wm, out, 1e-9, 7);
    }
};
#ifdef PARMCB_HAVE_TBB
struct LevelGraphTbb {
    template<class G, class WM, class Out>
    static double run(const G &g, const WM &wm, Out out) {
        return parmcb::mcb_sva_directed_tbb(g, wm, out, 1e-9, 7);
    }
};
struct PairPathsTbb {
    template<class G, class WM, class Out>
    static double run(const G &g, const WM &wm, Out out) {
        return parmcb::mcb_dir_sva_signed_monte_carlo_tbb(g, wm, out, 1e-9, 7);
    }
};
#define DIRECTED_ALGORITHMS LevelGraph, PairPaths, DirectedIsoBinarySearch, LevelGraphTbb, PairPathsTbb
#else
#define DIRECTED_ALGORITHMS LevelGraph, PairPaths, DirectedIsoBinarySearch
#endif

/*
 * Graph construction and random instances
 */
template<class G>
static G build(std::size_t n, const std::vector<oracle::EdgeSpec> &edges) {
    G g(n);
    for (const auto &e : edges)
        add_edge(e.s, e.t, e.w, g);
    return g;
}

/*
 * Random edges with integer weights in [1,4], and zero with probability zero_percent. Self loops and parallel edges
 * (also antiparallel) only if allowed.
 */
static std::vector<oracle::EdgeSpec> random_zero_edges(std::mt19937 &rng, std::size_t n, std::size_t m, int zero_percent,
        bool allow_loops, bool allow_parallel) {
    std::vector<oracle::EdgeSpec> edges;
    std::set<std::pair<std::size_t, std::size_t>> used;
    std::size_t attempts = 0;
    while (edges.size() < m && attempts++ < 100 * m) {
        std::size_t s = rng() % n, t = rng() % n;
        if (s == t && !allow_loops)
            continue;
        if (!allow_parallel && s != t) {
            if (used.count( { std::min(s, t), std::max(s, t) }))
                continue;
            used.insert( { std::min(s, t), std::max(s, t) });
        }
        double w = static_cast<int>(rng() % 100) < zero_percent ? 0.0 : 1.0 + rng() % 4;
        edges.push_back( { s, t, w });
    }
    return edges;
}

/*
 * Checks of the output
 */
static double cycles_weight(const UGraph &g, const std::vector<UCycle> &cycles) {
    auto weight = get(edge_weight, g);
    double total = 0;
    for (const auto &c : cycles)
        for (const auto &e : c)
            total += weight[e];
    return total;
}

static double cycles_weight(const DiGraph &g, const std::vector<DiCycle> &cycles) {
    auto weight = get(edge_weight, g);
    double total = 0;
    for (const auto &c : cycles)
        for (const auto &e : c)
            total += weight[e.first];
    return total;
}

/*
 * Every cycle is a simple cycle, given as a walk: no repeated edge, every vertex has degree two, and consecutive edges
 * share a vertex.
 */
static bool is_simple_walk(const UGraph &g, const UCycle &cycle) {
    if (cycle.empty())
        return false;
    std::set<UEdge> seen;
    std::map<std::size_t, int> degree;
    for (const auto &e : cycle) {
        if (!seen.insert(e).second)
            return false;
        degree[source(e, g)]++;
        degree[target(e, g)]++;
    }
    for (const auto &d : degree)
        if (d.second != 2)
            return false;
    std::vector<UEdge> v(cycle.begin(), cycle.end());
    for (std::size_t i = 0; i < v.size(); i++) {
        const UEdge &a = v[i], &b = v[(i + 1) % v.size()];
        if (v.size() > 1 && source(a, g) != source(b, g) && source(a, g) != target(b, g) && target(a, g) != source(b, g)
                && target(a, g) != target(b, g))
            return false;
    }
    return true;
}

/*
 * A directed walk: following the coefficients, every edge starts where the previous one ended and the walk is closed,
 * and the vertices are distinct.
 */
static bool is_simple_walk(const DiGraph &g, const DiCycle &cycle) {
    if (cycle.empty())
        return false;
    std::set<DiEdge> seen;
    std::set<std::size_t> vertices;
    const auto &first = cycle.front();
    std::size_t start = first.second > 0 ? source(first.first, g) : target(first.first, g);
    std::size_t cur = start;
    for (const auto &ce : cycle) {
        if (ce.second != 1 && ce.second != -1)
            return false;
        if (!seen.insert(ce.first).second)
            return false;
        if (!vertices.insert(cur).second)
            return false;
        if (ce.second > 0) {
            if (source(ce.first, g) != cur)
                return false;
            cur = target(ce.first, g);
        } else {
            if (target(ce.first, g) != cur)
                return false;
            cur = source(ce.first, g);
        }
    }
    return cur == start;
}

template<class Graph, class Cycles>
static bool all_simple_walks(const Graph &g, const Cycles &cycles) {
    for (const auto &c : cycles)
        if (!is_simple_walk(g, c))
            return false;
    return true;
}

/*
 * Run an algorithm through the zero weight wrapper, and check what the algorithm receives: positive weights, and in
 * the simple mode no self loops and no parallel edges.
 */
template<class Algo, class Graph, class Cycles>
static double run_undirected(const Graph &g, Cycles &cycles, parmcb::reduced_graph mode) {
    return parmcb::mcb_with_zero_weights(g, get(edge_weight, g), std::back_inserter(cycles),
            [mode](const auto &h, const auto &wh, auto out) {
                CHECK(!parmcb::has_non_positive_weights(h, wh));
                if (mode == parmcb::reduced_graph::simple) {
                    CHECK(!parmcb::has_loops(h));
                    CHECK(!parmcb::has_multiple_edges(h));
                }
                return Algo::run(h, wh, out);
            }, mode);
}

template<class Algo, class Graph, class Cycles>
static double run_directed(const Graph &g, Cycles &cycles, parmcb::reduced_graph mode) {
    return parmcb::mcb_dir_with_zero_weights(g, get(edge_weight, g), std::back_inserter(cycles),
            [mode](const auto &h, const auto &wh, auto out) {
                CHECK(!parmcb::has_non_positive_weights(h, wh));
                if (mode == parmcb::reduced_graph::simple) {
                    CHECK(!parmcb::has_loops(h));
                    CHECK(!parmcb::has_multiple_edges(h));
                }
                return Algo::run(h, wh, out);
            }, mode);
}

/*
 * Small deterministic cases
 */
TEST_CASE_TEMPLATE("undirected, zero triangle and positive cycles", Algo, UNDIRECTED_ALGORITHMS) {
    // vertices 0,1,2 are connected by a zero triangle, and a cycle 2-3-4-0 and a chord 0-3 are attached
    UGraph g(5);
    add_edge(0, 1, 0.0, g);
    add_edge(1, 2, 0.0, g);
    add_edge(2, 0, 0.0, g);
    add_edge(2, 3, 2.0, g);
    add_edge(3, 4, 1.0, g);
    add_edge(4, 0, 1.0, g);
    add_edge(0, 3, 5.0, g);

    std::vector<UCycle> cycles;
    double w = run_undirected<Algo>(g, cycles, parmcb::reduced_graph::simple);
    // the zero triangle, 2-3-4-0 of weight 4, and 0-3 with the zero path to 2 and the edge 2-3 of weight 7
    CHECK(w == doctest::Approx(11.0));
    CHECK(cycles.size() == 3);
    CHECK(parmcb::is_undirected_cycle_basis(g, cycles));
    CHECK(all_simple_walks(g, cycles));
    CHECK(cycles_weight(g, cycles) == doctest::Approx(w));
}

TEST_CASE_TEMPLATE("directed, zero triangle and positive cycles", Algo, DIRECTED_ALGORITHMS) {
    DiGraph g(5);
    add_edge(0, 1, 0.0, g);
    add_edge(1, 2, 0.0, g);
    add_edge(0, 2, 0.0, g);
    add_edge(2, 3, 2.0, g);
    add_edge(3, 4, 1.0, g);
    add_edge(4, 0, 1.0, g);
    add_edge(3, 0, 5.0, g);

    std::vector<DiCycle> cycles;
    double w = run_directed<Algo>(g, cycles, parmcb::reduced_graph::multigraph);
    CHECK(w == doctest::Approx(11.0));
    CHECK(cycles.size() == 3);
    CHECK(parmcb::is_directed_cycle_basis(g, cycles));
    CHECK(all_simple_walks(g, cycles));
    CHECK(cycles_weight(g, cycles) == doctest::Approx(w));
}

TEST_CASE_TEMPLATE("undirected, a cycle through a zero path which is not the shortest one", Algo, UNDIRECTED_ALGORITHMS) {
    // a cycle may leave a zero component and enter it again, as 0-3-1-4 where 0 and 1 are joined by a zero path
    // 0-2-1. The minimum basis consists of the two cycles 0-3-1-2 and 0-4-1-2, and 0-3-1-4 is their sum
    UGraph g(5);
    add_edge(0, 2, 0.0, g);
    add_edge(2, 1, 0.0, g);
    add_edge(0, 3, 1.0, g);
    add_edge(3, 1, 1.0, g);
    add_edge(0, 4, 1.0, g);
    add_edge(4, 1, 1.0, g);
    std::vector<UCycle> cycles;
    double w = run_undirected<Algo>(g, cycles, parmcb::reduced_graph::simple);
    CHECK(w == doctest::Approx(4.0));
    CHECK(cycles.size() == 2);
    CHECK(parmcb::is_undirected_cycle_basis(g, cycles));
    CHECK(all_simple_walks(g, cycles));
}

TEST_CASE_TEMPLATE("undirected, all edges of weight zero", Algo, UNDIRECTED_ALGORITHMS) {
    UGraph g(5);
    add_edge(0, 1, 0.0, g);
    add_edge(1, 2, 0.0, g);
    add_edge(2, 0, 0.0, g);
    add_edge(2, 3, 0.0, g);
    add_edge(3, 0, 0.0, g);
    add_edge(3, 3, 0.0, g);
    add_edge(0, 1, 0.0, g);
    int calls = 0;
    std::vector<UCycle> cycles;
    double w = parmcb::mcb_with_zero_weights(g, get(edge_weight, g), std::back_inserter(cycles),
            [&calls](const auto &h, const auto &wh, auto out) {
                calls++;
                return Algo::run(h, wh, out);
            }, parmcb::reduced_graph::simple);
    CHECK(w == 0.0);
    CHECK(calls == 0); // nothing remains after the contraction
    CHECK(cycles.size() == 7 - 4 + 1);
    CHECK(parmcb::is_undirected_cycle_basis(g, cycles));
    CHECK(all_simple_walks(g, cycles));
}

TEST_CASE_TEMPLATE("directed, all edges of weight zero", Algo, DIRECTED_ALGORITHMS) {
    DiGraph g(4);
    add_edge(0, 1, 0.0, g);
    add_edge(1, 2, 0.0, g);
    add_edge(0, 2, 0.0, g);
    add_edge(2, 0, 0.0, g);
    add_edge(3, 3, 0.0, g);
    add_edge(2, 3, 0.0, g);
    std::vector<DiCycle> cycles;
    double w = run_directed<Algo>(g, cycles, parmcb::reduced_graph::multigraph);
    CHECK(w == 0.0);
    CHECK(cycles.size() == 6 - 4 + 1);
    CHECK(parmcb::is_directed_cycle_basis(g, cycles));
    CHECK(all_simple_walks(g, cycles));
}

TEST_CASE_TEMPLATE("undirected, zero weight forest, tree and empty graph have no cycles", Algo, UNDIRECTED_ALGORITHMS) {
    UGraph g(6);
    add_edge(0, 1, 0.0, g);
    add_edge(1, 2, 0.0, g);
    add_edge(2, 3, 1.0, g);
    add_edge(3, 4, 0.0, g);
    std::vector<UCycle> cycles;
    CHECK(run_undirected<Algo>(g, cycles, parmcb::reduced_graph::simple) == 0.0);
    CHECK(cycles.empty());

    UGraph empty;
    CHECK(run_undirected<Algo>(empty, cycles, parmcb::reduced_graph::simple) == 0.0);
    CHECK(cycles.empty());

    UGraph single(1);
    CHECK(run_undirected<Algo>(single, cycles, parmcb::reduced_graph::simple) == 0.0);
    CHECK(cycles.empty());
}

TEST_CASE_TEMPLATE("directed, zero weight forest, tree and empty graph have no cycles", Algo, DIRECTED_ALGORITHMS) {
    DiGraph g(6);
    add_edge(0, 1, 0.0, g);
    add_edge(2, 1, 0.0, g);
    add_edge(2, 3, 1.0, g);
    add_edge(3, 4, 0.0, g);
    std::vector<DiCycle> cycles;
    CHECK(run_directed<Algo>(g, cycles, parmcb::reduced_graph::multigraph) == 0.0);
    CHECK(cycles.empty());

    DiGraph empty;
    CHECK(run_directed<Algo>(empty, cycles, parmcb::reduced_graph::multigraph) == 0.0);
    CHECK(cycles.empty());
}

TEST_CASE_TEMPLATE("undirected, loops and parallel edges without zero weights", Algo, UNDIRECTED_ALGORITHMS) {
    UGraph g(3);
    add_edge(0, 0, 4.0, g);
    add_edge(0, 1, 1.0, g);
    add_edge(0, 1, 2.0, g);
    add_edge(0, 1, 7.0, g);
    add_edge(1, 0, 3.0, g);
    add_edge(1, 2, 1.0, g);
    add_edge(2, 2, 1.0, g);
    std::vector<UCycle> cycles;
    double w = run_undirected<Algo>(g, cycles, parmcb::reduced_graph::simple);
    std::size_t d;
    CHECK(w == doctest::Approx(oracle::minimum_cycle_basis_weight_gf2(3, { { 0, 0, 4 }, { 0, 1, 1 }, { 0, 1, 2 },
            { 0, 1, 7 }, { 1, 0, 3 }, { 1, 2, 1 }, { 2, 2, 1 } }, &d)));
    CHECK(cycles.size() == d);
    CHECK(parmcb::is_undirected_cycle_basis(g, cycles));
    CHECK(all_simple_walks(g, cycles));
}

TEST_CASE("the weight of the input graph is not changed by the reduction") {
    // without zero weights and in a simple graph the result is the one of the algorithm
    std::mt19937 rng(5);
    for (int it = 0; it < 30; it++) {
        auto edges = random_zero_edges(rng, 12, 25, 0, false, false);
        UGraph g = build<UGraph>(12, edges);
        std::vector<UCycle> direct, wrapped;
        double a = parmcb::mcb_sva_signed(g, get(edge_weight, g), std::back_inserter(direct));
        double b = run_undirected<Signed>(g, wrapped, parmcb::reduced_graph::simple);
        CHECK(a == doctest::Approx(b));
        CHECK(direct.size() == wrapped.size());
        CHECK(parmcb::is_undirected_cycle_basis(g, wrapped));
    }
}

TEST_CASE("invalid weights are rejected") {
    UGraph g(3);
    add_edge(0, 1, 1.0, g);
    add_edge(1, 2, 1.0, g);
    add_edge(2, 0, 1.0, g);
    auto algo = [](const auto &h, const auto &wh, auto out) {
        return parmcb::mcb_sva_signed(h, wh, out);
    };
    std::vector<UCycle> cycles;
    CHECK(parmcb::mcb_with_zero_weights(g, get(edge_weight, g), std::back_inserter(cycles), algo,
            parmcb::reduced_graph::simple) == doctest::Approx(3.0));

    for (double bad : { -1.0, std::numeric_limits<double>::infinity(), std::numeric_limits<double>::quiet_NaN() }) {
        UGraph h(3);
        add_edge(0, 1, 1.0, h);
        add_edge(1, 2, bad, h);
        add_edge(2, 0, 0.0, h);
        std::vector<UCycle> out;
        CHECK_THROWS_AS(parmcb::mcb_with_zero_weights(h, get(edge_weight, h), std::back_inserter(out), algo),
                std::invalid_argument);
        CHECK(out.empty());
        DiGraph d(3);
        add_edge(0, 1, 1.0, d);
        add_edge(1, 2, bad, d);
        add_edge(2, 0, 0.0, d);
        std::vector<DiCycle> dout;
        CHECK_THROWS_AS(parmcb::mcb_dir_with_zero_weights(d, get(edge_weight, d), std::back_inserter(dout),
                [](const auto &h, const auto &wh, auto o) { return parmcb::mcb_sva_directed(h, wh, o); }),
                std::invalid_argument);
    }
}

TEST_CASE("other graph types and weight types") {
    // integer weights and a list as the out edge container
    typedef adjacency_list<listS, vecS, undirectedS, no_property, property<edge_weight_t, int> > IGraph;
    IGraph g(5);
    add_edge(0, 1, 0, g);
    add_edge(1, 2, 0, g);
    add_edge(2, 0, 3, g);
    add_edge(2, 3, 1, g);
    add_edge(3, 4, 2, g);
    add_edge(4, 0, 0, g);
    add_edge(3, 0, 4, g);
    std::vector<std::list<graph_traits<IGraph>::edge_descriptor>> cycles;
    double w = parmcb::mcb_with_zero_weights(g, get(edge_weight, g), std::back_inserter(cycles),
            [](const auto &h, const auto &wh, auto out) { return parmcb::mcb_sva_signed(h, wh, out); },
            parmcb::reduced_graph::simple);
    CHECK(parmcb::is_undirected_cycle_basis(g, cycles));
    double total = 0;
    for (const auto &c : cycles)
        for (const auto &e : c)
            total += get(edge_weight, g, e);
    CHECK(total == doctest::Approx(w));

    // a separate weight map: a vector indexed by the order of the edges
    UGraph u(4);
    std::map<UEdge, double> by_edge;
    auto add = [&](std::size_t s, std::size_t t, double x) {
        by_edge[add_edge(s, t, 1.0, u).first] = x;
    };
    add(0, 1, 0.0);
    add(1, 2, 1.0);
    add(2, 0, 0.0);
    add(2, 3, 2.0);
    add(3, 0, 0.0);
    boost::associative_property_map<std::map<UEdge, double>> wm(by_edge);
    std::vector<UCycle> ucycles;
    double uw = parmcb::mcb_with_zero_weights(u, wm, std::back_inserter(ucycles),
            [](const auto &h, const auto &wh, auto out) { return parmcb::mcb_sva_signed(h, wh, out); },
            parmcb::reduced_graph::simple);
    CHECK(uw == doctest::Approx(3.0)); // 0-1-2 closes with weight 1, 0-2-3 with weight 2
    CHECK(parmcb::is_undirected_cycle_basis(u, ucycles));
}

TEST_CASE("the order of the output: walk order, zero weight loops are never given to the algorithm") {
    DiGraph g(3);
    add_edge(0, 0, 0.0, g);
    add_edge(0, 1, 0.0, g);
    add_edge(1, 0, 0.0, g);
    add_edge(1, 2, 3.0, g);
    add_edge(2, 1, 1.0, g);
    add_edge(2, 2, 2.0, g);
    std::vector<DiCycle> cycles;
    int calls = 0;
    double w = parmcb::mcb_dir_with_zero_weights(g, get(edge_weight, g), std::back_inserter(cycles),
            [&calls](const auto &h, const auto &wh, auto out) {
                calls++;
                CHECK(!parmcb::has_non_positive_weights(h, wh));
                return parmcb::mcb_sva_directed(h, wh, out, 1e-9, 1);
            });
    CHECK(calls == 1);
    CHECK(w == doctest::Approx(6.0));
    CHECK(cycles.size() == 4);
    CHECK(parmcb::is_directed_cycle_basis(g, cycles));
    CHECK(all_simple_walks(g, cycles));
    // the first cycles are the ones of weight zero
    CHECK(cycles_weight(g, std::vector<DiCycle>(cycles.begin(), cycles.begin() + 2)) == 0.0);
}

/*
 * Random tiny graphs against the brute force oracles, for all algorithms. Zero weights, self loops, parallel edges.
 */
TEST_CASE_TEMPLATE("undirected random multigraphs against the brute force oracle", Algo, UNDIRECTED_ALGORITHMS) {
    std::mt19937 rng(20260101);
    for (int it = 0; it < 150; it++) {
        std::size_t n = 2 + rng() % 6, m = 1 + rng() % 11;
        auto edges = random_zero_edges(rng, n, m, 35, true, true);
        UGraph g = build<UGraph>(n, edges);
        std::size_t d;
        double expected = oracle::minimum_cycle_basis_weight_gf2(n, edges, &d);

        std::vector<UCycle> cycles;
        double w = run_undirected<Algo>(g, cycles, parmcb::reduced_graph::simple);
        CHECK(w == doctest::Approx(expected));
        CHECK(cycles.size() == d);
        CHECK(parmcb::is_undirected_cycle_basis(g, cycles));
        CHECK(all_simple_walks(g, cycles));
        CHECK(cycles_weight(g, cycles) == doctest::Approx(w));
    }
}

TEST_CASE_TEMPLATE("directed random multigraphs against the brute force oracle", Algo, DIRECTED_ALGORITHMS) {
    std::mt19937 rng(20260102);
    for (int it = 0; it < 80; it++) {
        std::size_t n = 2 + rng() % 5, m = 1 + rng() % 9;
        auto edges = random_zero_edges(rng, n, m, 35, true, true);
        DiGraph g = build<DiGraph>(n, edges);
        std::size_t d;
        double expected = oracle::minimum_cycle_basis_weight(n, edges, &d);

        for (auto mode : { parmcb::reduced_graph::multigraph, parmcb::reduced_graph::simple }) {
            std::vector<DiCycle> cycles;
            double w = run_directed<Algo>(g, cycles, mode);
            CHECK(w == doctest::Approx(expected));
            CHECK(cycles.size() == d);
            CHECK(parmcb::is_directed_cycle_basis(g, cycles));
            CHECK(all_simple_walks(g, cycles));
            CHECK(cycles_weight(g, cycles) == doctest::Approx(w));
        }
    }
}

TEST_CASE("undirected random multigraphs with many zero weights, multigraph mode with the approximation algorithm") {
    std::mt19937 rng(20260103);
    for (int it = 0; it < 150; it++) {
        std::size_t n = 2 + rng() % 6, m = 1 + rng() % 11;
        auto edges = random_zero_edges(rng, n, m, 60, true, true);
        UGraph g = build<UGraph>(n, edges);
        std::size_t d;
        double expected = oracle::minimum_cycle_basis_weight_gf2(n, edges, &d);
        for (std::size_t k : { 1, 2, 3 }) {
            std::vector<UCycle> cycles;
            double w = parmcb::mcb_with_zero_weights(g, get(edge_weight, g), std::back_inserter(cycles),
                    [k](const auto &h, const auto &wh, auto out) {
                        CHECK(!parmcb::has_non_positive_weights(h, wh));
                        return parmcb::approx_mcb_sva_signed(h, wh, k, out);
                    });
            CHECK(w >= expected - 1e-9);
            CHECK(w <= (2.0 * k - 1.0) * expected + 1e-9);
            if (k == 1)
                CHECK(w == doctest::Approx(expected));
            CHECK(cycles.size() == d);
            CHECK(parmcb::is_undirected_cycle_basis(g, cycles));
            CHECK(all_simple_walks(g, cycles));
            CHECK(cycles_weight(g, cycles) == doctest::Approx(w));
        }
    }
}

TEST_CASE("directed random multigraphs, approximation algorithm") {
    std::mt19937 rng(20260104);
    for (int it = 0; it < 60; it++) {
        std::size_t n = 2 + rng() % 5, m = 1 + rng() % 9;
        auto edges = random_zero_edges(rng, n, m, 50, true, true);
        DiGraph g = build<DiGraph>(n, edges);
        std::size_t d;
        double expected = oracle::minimum_cycle_basis_weight(n, edges, &d);
        for (std::size_t k : { 1, 2 }) {
            std::vector<DiCycle> cycles;
            double w = parmcb::mcb_dir_with_zero_weights(g, get(edge_weight, g), std::back_inserter(cycles),
                    [k](const auto &h, const auto &wh, auto out) {
                        return parmcb::approx_mcb_sva_directed(h, wh, k, out, 1e-9, 3);
                    });
            CHECK(w >= expected - 1e-9);
            CHECK(w <= (2.0 * k - 1.0) * expected + 1e-9);
            CHECK(cycles.size() == d);
            CHECK(parmcb::is_directed_cycle_basis(g, cycles));
            CHECK(all_simple_walks(g, cycles));
        }
    }
}

/*
 * Medium graphs, where no brute force is possible. The reference is an independent method, the perturbation of the
 * weights: with w' = w * M + 1 and M larger than the number of edges of any basis, a minimum basis for w' is a minimum
 * basis for w, and its weight is M * W + (number of edges), thus W = floor(W' / M). The perturbed graph has no zero
 * weights, so the algorithm is applied directly.
 */
TEST_CASE("undirected medium graphs against the perturbation of the weights") {
    std::mt19937 rng(20260105);
    for (int it = 0; it < 40; it++) {
        std::size_t n = 10 + rng() % 25, m = n + rng() % (2 * n);
        int zero_percent = 10 + rng() % 70;
        auto edges = random_zero_edges(rng, n, m, zero_percent, false, false);
        UGraph g = build<UGraph>(n, edges);

        const double M = static_cast<double>(n * edges.size() + 1);
        auto perturbed = edges;
        for (auto &e : perturbed)
            e.w = e.w * M + 1.0;
        UGraph gp = build<UGraph>(n, perturbed);
        std::vector<UCycle> reference;
        double wp = parmcb::mcb_sva_signed(gp, get(edge_weight, gp), std::back_inserter(reference));
        double expected = std::floor(wp / M);

        std::vector<UCycle> cycles;
        double w = run_undirected<Signed>(g, cycles, parmcb::reduced_graph::simple);
        CHECK(w == doctest::Approx(expected));
        CHECK(cycles.size() == reference.size());
        CHECK(parmcb::is_undirected_cycle_basis(g, cycles));
        CHECK(all_simple_walks(g, cycles));
        CHECK(cycles_weight(g, cycles) == doctest::Approx(w));

        // other algorithms agree
        std::vector<UCycle> other;
        CHECK(run_undirected<IsoTrees>(g, other, parmcb::reduced_graph::simple) == doctest::Approx(expected));
        other.clear();
        CHECK(run_undirected<FvsTrees>(g, other, parmcb::reduced_graph::simple) == doctest::Approx(expected));
    }
}

TEST_CASE("undirected medium graphs with loops and parallel edges against the perturbation of the weights") {
    std::mt19937 rng(20260106);
    for (int it = 0; it < 30; it++) {
        std::size_t n = 8 + rng() % 15, m = n + rng() % (2 * n);
        auto edges = random_zero_edges(rng, n, m, 40, true, true);
        UGraph g = build<UGraph>(n, edges);

        const double M = static_cast<double>(n * edges.size() + 1);
        auto perturbed = edges;
        for (auto &e : perturbed)
            e.w = e.w * M + 1.0;
        UGraph gp = build<UGraph>(n, perturbed);
        // the perturbed graph has loops and parallel edges, which the exact algorithm does not support, but the
        // approximation algorithm with k = 1 is exact and does
        std::vector<UCycle> reference;
        double wp = parmcb::approx_mcb_sva_signed(gp, get(edge_weight, gp), 1, std::back_inserter(reference));
        double expected = std::floor(wp / M);

        std::vector<UCycle> cycles;
        double w = run_undirected<Signed>(g, cycles, parmcb::reduced_graph::simple);
        CHECK(w == doctest::Approx(expected));
        CHECK(parmcb::is_undirected_cycle_basis(g, cycles));
        CHECK(all_simple_walks(g, cycles));
    }
}

TEST_CASE("directed medium graphs against the perturbation of the weights") {
    std::mt19937 rng(20260107);
    for (int it = 0; it < 25; it++) {
        std::size_t n = 6 + rng() % 8, m = n + rng() % (n + 3);
        auto edges = random_zero_edges(rng, n, m, 10 + rng() % 60, true, true);
        DiGraph g = build<DiGraph>(n, edges);

        const double M = static_cast<double>(n * edges.size() + 1);
        auto perturbed = edges;
        for (auto &e : perturbed)
            e.w = e.w * M + 1.0;
        DiGraph gp = build<DiGraph>(n, perturbed);
        std::vector<DiCycle> reference;
        double wp = parmcb::mcb_dir_sva_signed_monte_carlo(gp, get(edge_weight, gp), std::back_inserter(reference), 1e-9, 5);
        double expected = std::floor(wp / M);

        for (auto mode : { parmcb::reduced_graph::multigraph, parmcb::reduced_graph::simple }) {
            std::vector<DiCycle> cycles;
            double w = run_directed<PairPaths>(g, cycles, mode);
            CHECK(w == doctest::Approx(expected));
            CHECK(cycles.size() == reference.size());
            CHECK(parmcb::is_directed_cycle_basis(g, cycles));
            CHECK(all_simple_walks(g, cycles));
            CHECK(cycles_weight(g, cycles) == doctest::Approx(w));
        }
    }
}

TEST_CASE("long zero weight paths and large zero components") {
    // a zero path of 200 vertices closed by two heavier edges at the ends, which have to be connected through it
    const std::size_t len = 200;
    UGraph g(len + 2);
    for (std::size_t i = 0; i + 1 < len; i++)
        add_edge(i, i + 1, 0.0, g);
    add_edge(len - 1, len, 2.0, g);
    add_edge(len, 0, 3.0, g);
    add_edge(len, len / 2, 1.0, g);
    add_edge(len + 1, 7, 1.0, g);
    add_edge(len + 1, len - 3, 1.0, g);
    std::vector<UCycle> cycles;
    double w = run_undirected<Signed>(g, cycles, parmcb::reduced_graph::simple);
    CHECK(parmcb::is_undirected_cycle_basis(g, cycles));
    CHECK(all_simple_walks(g, cycles));
    CHECK(cycles_weight(g, cycles) == doctest::Approx(w));
    // the cycles: len-(len/2)-... of weight 2+1, 3+1, and 1+1 through the dummy vertex
    CHECK(w == doctest::Approx(3.0 + 4.0 + 2.0));

    DiGraph d(len + 2);
    for (std::size_t i = 0; i + 1 < len; i++)
        add_edge(i + 1, i, 0.0, d); // the zero path is directed against the traversal
    add_edge(len - 1, len, 2.0, d);
    add_edge(len, 0, 3.0, d);
    add_edge(len, len / 2, 1.0, d);
    add_edge(len + 1, 7, 1.0, d);
    add_edge(len + 1, len - 3, 1.0, d);
    std::vector<DiCycle> dcycles;
    double dw = run_directed<PairPaths>(d, dcycles, parmcb::reduced_graph::multigraph);
    CHECK(dw == doctest::Approx(w));
    CHECK(parmcb::is_directed_cycle_basis(d, dcycles));
    CHECK(all_simple_walks(d, dcycles));
}

TEST_CASE("disconnected graphs with zero weights") {
    std::mt19937 rng(20260108);
    for (int it = 0; it < 40; it++) {
        // two independent random graphs on disjoint vertex sets, and isolated vertices
        auto a = random_zero_edges(rng, 5, 8, 40, false, false);
        auto b = random_zero_edges(rng, 5, 8, 40, false, false);
        std::vector<oracle::EdgeSpec> edges = a;
        for (auto e : b) {
            e.s += 6;
            e.t += 6;
            edges.push_back(e);
        }
        UGraph g = build<UGraph>(13, edges);
        std::size_t d;
        double expected = oracle::minimum_cycle_basis_weight_gf2(13, edges, &d);
        std::vector<UCycle> cycles;
        double w = run_undirected<Signed>(g, cycles, parmcb::reduced_graph::simple);
        CHECK(w == doctest::Approx(expected));
        CHECK(cycles.size() == d);
        CHECK(parmcb::is_undirected_cycle_basis(g, cycles));
    }
}
