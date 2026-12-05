//    Copyright (C) Dimitrios Michail 2019 - 2026.
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE_1_0.txt or copy at
// http://www.boost.org/LICENSE_1_0.txt)

#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"

#include <algorithm>
#include <list>
#include <random>
#include <set>
#include <vector>

#include <boost/graph/adjacency_list.hpp>

#include <parmcb/parmcb.hpp>
#include <parmcb/verify_minimum.hpp>
#include "directed_oracle.hpp"

using namespace boost;
typedef adjacency_list<vecS, vecS, undirectedS, no_property, property<edge_weight_t, double> > Graph;
typedef graph_traits<Graph>::edge_descriptor Edge;
typedef std::list<Edge> EdgeList;

static Graph make_graph(std::size_t n, const std::vector<oracle::EdgeSpec> &edges) {
    Graph g(n);
    for (const auto &e : edges)
        add_edge(e.s, e.t, e.w, g);
    return g;
}

struct Run {
    double weight;
    std::vector<EdgeList> cycles;
    std::vector<EdgeList> certificate;
};

static Run run_certified(Graph &g) {
    Run r;
    r.weight = parmcb::mcb_sva_signed_certified(g, get(edge_weight, g), std::back_inserter(r.cycles),
            std::back_inserter(r.certificate));
    return r;
}

static double weight_of(const Graph &g, const EdgeList &c) {
    double w = 0.0;
    for (const auto &e : c)
        w += get(edge_weight, g, e);
    return w;
}

/* the symmetric difference of two sets of edges */
static EdgeList difference(const EdgeList &a, const EdgeList &b) {
    std::set<Edge> s(a.begin(), a.end());
    for (const auto &e : b) {
        if (!s.erase(e))
            s.insert(e);
    }
    return EdgeList(s.begin(), s.end());
}

TEST_CASE("the certificate has a vector for every cycle, and the output is the one without a certificate") {
    std::mt19937 rng(31);
    for (int iteration = 0; iteration < 60; iteration++) {
        const std::size_t n = 3 + rng() % 8;
        auto edges = oracle::random_edges(rng, n, n + rng() % 12, true, 7);
        Graph g = make_graph(n, edges);
        std::vector<EdgeList> plain;
        const double w = parmcb::mcb_sva_signed(g, get(edge_weight, g), std::back_inserter(plain));
        Run r = run_certified(g);
        INFO("iteration " << iteration << " n=" << n << " m=" << edges.size());
        CHECK(r.weight == w);
        CHECK(r.cycles == plain);
        CHECK(r.certificate.size() == r.cycles.size());
        // the vectors are made of distinct edges
        for (const auto &s : r.certificate) {
            std::set<Edge> distinct(s.begin(), s.end());
            CHECK(distinct.size() == s.size());
        }
        // a sink which ignores the certificate is accepted
        std::vector<EdgeList> plain2;
        CHECK(parmcb::mcb_sva_signed_certified(g, get(edge_weight, g), std::back_inserter(plain2),
                parmcb::detail::NoCertificate()) == w);
        CHECK(plain2 == plain);
    }
}

TEST_CASE("the certificate of the algorithm is accepted, and the weight is the one of the brute force oracle") {
    std::mt19937 rng(32);
    for (int iteration = 0; iteration < 200; iteration++) {
        const std::size_t n = 3 + rng() % 8;
        auto edges = oracle::random_edges(rng, n, n + rng() % 14, true, 7);
        Graph g = make_graph(n, edges);
        Run r = run_certified(g);
        INFO("iteration " << iteration << " n=" << n << " m=" << edges.size());
        CHECK(r.weight == doctest::Approx(oracle::minimum_cycle_basis_weight_gf2(n, edges)));
        auto result = parmcb::check_minimum_cycle_basis(g, get(edge_weight, g), r.cycles, r.certificate);
        CHECK_MESSAGE(result.valid, result.reason);
        CHECK(parmcb::is_minimum_cycle_basis(g, get(edge_weight, g), r.cycles, r.certificate, 1e-9, false));
    }
}

TEST_CASE("the certificate is accepted on larger graphs, with floating point weights and ties") {
    std::mt19937 rng(33);
    for (int iteration = 0; iteration < 12; iteration++) {
        const std::size_t n = 30 + rng() % 40;
        Graph g(n);
        std::set<std::pair<std::size_t, std::size_t>> used;
        for (std::size_t v = 1; v < n; v++) {
            const std::size_t u = rng() % v;
            used.insert({ u, v });
            add_edge(u, v, iteration % 2 ? 1.0 : 0.37 + (rng() % 50) * 0.11, g);
        }
        for (std::size_t i = 0; i < 2 * n; i++) {
            std::size_t a = rng() % n, b = rng() % n;
            if (a == b || !used.insert({ std::min(a, b), std::max(a, b) }).second)
                continue;
            add_edge(a, b, iteration % 2 ? 1.0 : 0.37 + (rng() % 50) * 0.11, g);
        }
        Run r = run_certified(g);
        auto result = parmcb::check_minimum_cycle_basis(g, get(edge_weight, g), r.cycles, r.certificate);
        INFO("iteration " << iteration << " n=" << n);
        CHECK_MESSAGE(result.valid, result.reason);
        // the same result with and without the parallel searches
        CHECK(parmcb::check_minimum_cycle_basis(g, get(edge_weight, g), r.cycles, r.certificate, 1e-9, false).valid);
    }
}

TEST_CASE("graphs without cycles and with disconnected parts") {
    Graph tree(5);
    add_edge(0, 1, 1.0, tree);
    add_edge(1, 2, 1.0, tree);
    add_edge(3, 4, 2.0, tree);
    Run r = run_certified(tree);
    CHECK(r.cycles.empty());
    CHECK(r.certificate.empty());
    CHECK(parmcb::is_minimum_cycle_basis(tree, get(edge_weight, tree), r.cycles, r.certificate));

    Graph g(7);
    add_edge(0, 1, 1.0, g);
    add_edge(1, 2, 2.0, g);
    add_edge(2, 0, 3.0, g);
    add_edge(3, 4, 1.0, g);
    add_edge(4, 5, 1.0, g);
    add_edge(5, 3, 1.0, g);
    Run r2 = run_certified(g);
    CHECK(r2.cycles.size() == 2);
    CHECK(parmcb::is_minimum_cycle_basis(g, get(edge_weight, g), r2.cycles, r2.certificate));
}

/*
 * The basis is replaced by another one, which has more weight. It must be rejected whatever the certificate is, since
 * the certificate proves the optimality of the original basis only.
 */
TEST_CASE("a basis which is not minimum is rejected with the certificate of the minimum one") {
    std::mt19937 rng(34);
    std::size_t rejected = 0;
    for (int iteration = 0; iteration < 150; iteration++) {
        const std::size_t n = 4 + rng() % 8;
        auto edges = oracle::random_edges(rng, n, n + 3 + rng() % 14, true, 7);
        Graph g = make_graph(n, edges);
        Run r = run_certified(g);
        if (r.cycles.size() < 2)
            continue;
        for (std::size_t i = 1; i < r.cycles.size(); i++) {
            for (std::size_t k = 0; k < i; k++) {
                // C_i is replaced by C_i + C_k, which is still a basis
                std::vector<EdgeList> cycles = r.cycles;
                cycles[i] = difference(r.cycles[i], r.cycles[k]);
                const double before = weight_of(g, r.cycles[i]);
                const double after = weight_of(g, cycles[i]);
                if (cycles[i].empty() || after <= before + 1e-9)
                    continue;
                INFO("iteration " << iteration << " i=" << i << " k=" << k);
                auto result = parmcb::check_minimum_cycle_basis(g, get(edge_weight, g), cycles, r.certificate);
                CHECK(!result.valid);
                CHECK(result.cycle == i);
                rejected++;
            }
        }
    }
    CHECK(rejected > 100);
}

TEST_CASE("a damaged certificate or basis is rejected") {
    std::mt19937 rng(35);
    std::size_t tested = 0;
    for (int iteration = 0; iteration < 100; iteration++) {
        const std::size_t n = 4 + rng() % 8;
        auto edges = oracle::random_edges(rng, n, n + 3 + rng() % 12, true, 7);
        Graph g = make_graph(n, edges);
        Run r = run_certified(g);
        const std::size_t N = r.cycles.size();
        if (N < 3)
            continue;
        auto weight = get(edge_weight, g);
        INFO("iteration " << iteration);

        // the vectors are in a different order: the intersections are not triangular any more
        {
            std::vector<EdgeList> certificate = r.certificate;
            std::reverse(certificate.begin(), certificate.end());
            bool same = true;
            for (std::size_t i = 0; i < N; i++)
                same = same && certificate[i] == r.certificate[i];
            if (!same) {
                CHECK(!parmcb::is_minimum_cycle_basis(g, weight, r.cycles, certificate));
                tested++;
            }
        }
        // the cycles of the basis in a different order
        {
            std::vector<EdgeList> cycles = r.cycles;
            std::swap(cycles[0], cycles[N - 1]);
            CHECK(!parmcb::is_minimum_cycle_basis(g, weight, cycles, r.certificate));
        }
        // a vector of the certificate with an edge removed or added
        {
            std::vector<EdgeList> certificate = r.certificate;
            // change the coefficient of one edge in the last vector: its intersection with the last cycle changes
            // only if the edge is in the cycle, so use one of them
            certificate[N - 1] = difference(certificate[N - 1], EdgeList(1, r.cycles[N - 1].front()));
            CHECK(!parmcb::is_minimum_cycle_basis(g, weight, r.cycles, certificate));
        }
        // fewer or more vectors than cycles
        {
            std::vector<EdgeList> certificate = r.certificate;
            certificate.pop_back();
            CHECK(!parmcb::is_minimum_cycle_basis(g, weight, r.cycles, certificate));
            certificate = r.certificate;
            certificate.push_back(EdgeList());
            CHECK(!parmcb::is_minimum_cycle_basis(g, weight, r.cycles, certificate));
        }
        // a cycle which is not a cycle
        {
            std::vector<EdgeList> cycles = r.cycles;
            cycles[1].pop_back();
            CHECK(!parmcb::is_minimum_cycle_basis(g, weight, cycles, r.certificate));
        }
    }
    CHECK(tested > 30);
}

TEST_CASE("the basis with the two triangles of a square with a diagonal is not a minimum one") {
    // the square has weight 4 and the triangles 7, hence the minimum is the square and one triangle
    Graph g(4);
    std::vector<Edge> e;
    e.push_back(add_edge(0, 1, 1.0, g).first);
    e.push_back(add_edge(1, 2, 1.0, g).first);
    e.push_back(add_edge(2, 3, 1.0, g).first);
    e.push_back(add_edge(3, 0, 1.0, g).first);
    e.push_back(add_edge(0, 2, 5.0, g).first);
    Run r = run_certified(g);
    CHECK(r.weight == 11.0);
    CHECK(parmcb::is_minimum_cycle_basis(g, get(edge_weight, g), r.cycles, r.certificate));

    std::vector<EdgeList> triangles = { EdgeList({ e[0], e[1], e[4] }), EdgeList({ e[2], e[3], e[4] }) };
    CHECK(parmcb::is_undirected_cycle_basis(g, triangles));
    CHECK(!parmcb::is_minimum_cycle_basis(g, get(edge_weight, g), triangles, r.certificate));
    // the other basis of weight 11 is also fine for the checker, when it comes with its own certificate
    std::vector<EdgeList> square_and_triangle = { EdgeList({ e[0], e[1], e[2], e[3] }), EdgeList({ e[2], e[3], e[4] }) };
    CHECK(parmcb::is_undirected_cycle_basis(g, square_and_triangle));
}

/*
 * All the algorithms which output a certificate: the certificate is accepted, the weight is the minimum, and the
 * parallel versions give the same cycles and the same certificate as the sequential ones.
 */
template<class Algorithm>
static void check_algorithm(const char *name, Algorithm algorithm, unsigned seed) {
    std::mt19937 rng(seed);
    for (int iteration = 0; iteration < 60; iteration++) {
        const std::size_t n = 3 + rng() % 9;
        auto edges = oracle::random_edges(rng, n, n + rng() % 16, true, 6);
        Graph g = make_graph(n, edges);
        Run r;
        r.weight = algorithm(g, std::back_inserter(r.cycles), std::back_inserter(r.certificate));
        INFO(name << " iteration " << iteration << " n=" << n << " m=" << edges.size());
        CHECK(r.weight == doctest::Approx(oracle::minimum_cycle_basis_weight_gf2(n, edges)));
        CHECK(r.certificate.size() == r.cycles.size());
        auto result = parmcb::check_minimum_cycle_basis(g, get(edge_weight, g), r.cycles, r.certificate);
        CHECK_MESSAGE(result.valid, result.reason);
    }
}

TEST_CASE("the certificate of the algorithms with trees is accepted") {
    typedef std::back_insert_iterator<std::vector<EdgeList>> Out;
    check_algorithm("fvs", [](Graph &g, Out o, Out c) {
        return parmcb::mcb_sva_fvs_trees_certified(g, get(edge_weight, g), o, c); }, 41);
    check_algorithm("iso", [](Graph &g, Out o, Out c) {
        return parmcb::mcb_sva_iso_trees_certified(g, get(edge_weight, g), o, c); }, 42);
    check_algorithm("horton", [](Graph &g, Out o, Out c) {
        return parmcb::mcb_sva_horton_trees_certified(g, get(edge_weight, g), o, c); }, 43);
#ifdef PARMCB_HAVE_TBB
    check_algorithm("signed tbb", [](Graph &g, Out o, Out c) {
        return parmcb::mcb_sva_signed_tbb_certified(g, get(edge_weight, g), o, c); }, 44);
    check_algorithm("fvs tbb", [](Graph &g, Out o, Out c) {
        return parmcb::mcb_sva_fvs_trees_tbb_certified(g, get(edge_weight, g), o, c); }, 45);
    check_algorithm("iso tbb", [](Graph &g, Out o, Out c) {
        return parmcb::mcb_sva_iso_trees_tbb_certified(g, get(edge_weight, g), o, c); }, 46);
    check_algorithm("horton tbb", [](Graph &g, Out o, Out c) {
        return parmcb::mcb_sva_horton_trees_tbb_certified(g, get(edge_weight, g), o, c); }, 47);
#endif
}

#ifdef PARMCB_HAVE_TBB
TEST_CASE("the parallel algorithms output a valid certificate, which is the same as the sequential one with the trees") {
    std::mt19937 rng(48);
    for (int iteration = 0; iteration < 20; iteration++) {
        const std::size_t n = 20 + rng() % 40;
        auto edges = oracle::random_edges(rng, n, n + rng() % 80, true, 4);
        Graph g = make_graph(n, edges);
        auto weight = get(edge_weight, g);
        INFO("iteration " << iteration << " n=" << n << " m=" << edges.size());

        Run a, b;
        a.weight = parmcb::mcb_sva_signed_certified(g, weight, std::back_inserter(a.cycles), std::back_inserter(a.certificate));
        b.weight = parmcb::mcb_sva_signed_tbb_certified(g, weight, std::back_inserter(b.cycles), std::back_inserter(b.certificate));
        // with ties the parallel search can find another one of the cycles of the same weight, and then the
        // certificates differ, but both are certificates of a minimum basis
        CHECK(a.weight == b.weight);
        CHECK(parmcb::is_minimum_cycle_basis(g, weight, a.cycles, a.certificate));
        CHECK(parmcb::is_minimum_cycle_basis(g, weight, b.cycles, b.certificate));

        Run c, d;
        c.weight = parmcb::mcb_sva_iso_trees_certified(g, weight, std::back_inserter(c.cycles), std::back_inserter(c.certificate));
        d.weight = parmcb::mcb_sva_iso_trees_tbb_certified(g, weight, std::back_inserter(d.cycles), std::back_inserter(d.certificate));
        CHECK(c.weight == d.weight);
        CHECK(c.cycles == d.cycles);
        CHECK(c.certificate == d.certificate);

        // the algorithms without a certificate give the same cycles
        std::vector<EdgeList> plain;
        parmcb::mcb_sva_iso_trees(g, weight, std::back_inserter(plain));
        CHECK(plain == c.cycles);
    }
}
#endif
