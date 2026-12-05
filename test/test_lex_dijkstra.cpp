//    Copyright (C) Dimitrios Michail 2019 - 2026.
// Distributed under the Boost Software License, Version 1.0.
//    (See accompanying file LICENSE_1_0.txt or copy at
//          https://www.boost.org/LICENSE_1_0.txt)

#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"

#include <random>
#include <set>
#include <tuple>
#include <vector>

#include <boost/graph/adjacency_list.hpp>
#include <boost/graph/dijkstra_shortest_paths.hpp>
#include <boost/property_map/function_property_map.hpp>

#include <parmcb/detail/lex_dijkstra.hpp>
#include <parmcb/detail/util.hpp>

/*
 * The fast shortest paths with the tie breaking of the isometric cycles collection must give exactly the distances and
 * the predecessors of the original, which is slow. They are compared for every vertex of random graphs, with many ties.
 */

using namespace boost;

template<class Graph>
static void compare_on(const Graph &g, const char *what) {
    typedef typename graph_traits<Graph>::vertex_descriptor Vertex;
    typedef typename graph_traits<Graph>::edge_descriptor Edge;
    typedef std::tuple<bool, Edge> Pred;
    auto weight = get(edge_weight, g);
    auto index_map = get(vertex_index, g);
    const std::size_t n = num_vertices(g);

    typename graph_traits<Graph>::vertex_iterator si, se;
    for (boost::tie(si, se) = vertices(g); si != se; ++si) {
        std::vector<double> d1(n, (std::numeric_limits<double>::max)()), d2 = d1;
        std::vector<Pred> p1(n, Pred(false, Edge())), p2 = p1;
        function_property_map<parmcb::detail::VertexIndexFunctor<Graph, double>, Vertex, double&> dm1(
                parmcb::detail::VertexIndexFunctor<Graph, double>(d1, index_map)), dm2(
                parmcb::detail::VertexIndexFunctor<Graph, double>(d2, index_map));
        function_property_map<parmcb::detail::VertexIndexFunctor<Graph, Pred>, Vertex, Pred&> pm1(
                parmcb::detail::VertexIndexFunctor<Graph, Pred>(p1, index_map)), pm2(
                parmcb::detail::VertexIndexFunctor<Graph, Pred>(p2, index_map));

        parmcb::lex_dijkstra(g, weight, *si, dm1, pm1);
        parmcb::lex_dijkstra_fast(g, weight, *si, dm2, pm2);

        for (std::size_t v = 0; v < n; v++) {
            INFO(what << " source " << index_map[*si] << " vertex " << v);
            REQUIRE(std::get<0>(p1[v]) == std::get<0>(p2[v]));
            if (std::get<0>(p1[v])) {
                CHECK(std::get<1>(p1[v]) == std::get<1>(p2[v]));
                CHECK(d1[v] == d2[v]);
            }
        }
    }
}

template<class Graph>
static Graph random_graph(std::mt19937 &rng, std::size_t n, std::size_t m, int max_weight, bool multi) {
    Graph g(n);
    std::set<std::pair<std::size_t, std::size_t>> used;
    for (std::size_t i = 0; i < m; i++) {
        std::size_t a = rng() % n, b = rng() % n;
        if (!multi && (a == b || !used.insert({ std::min(a, b), std::max(a, b) }).second))
            continue;
        add_edge(a, b, static_cast<double>(1 + rng() % max_weight), g);
    }
    return g;
}

typedef adjacency_list<vecS, vecS, undirectedS, no_property, property<edge_weight_t, double>> VecGraph;

TEST_CASE("fast lexicographic shortest paths, many ties (weights one and two)") {
    std::mt19937 rng(1);
    for (int it = 0; it < 150; it++) {
        const std::size_t n = 2 + rng() % 30;
        compare_on(random_graph<VecGraph>(rng, n, n + rng() % (3 * n), 2, false), "ties");
    }
}

TEST_CASE("fast lexicographic shortest paths, all weights equal") {
    std::mt19937 rng(2);
    for (int it = 0; it < 100; it++) {
        const std::size_t n = 2 + rng() % 30;
        compare_on(random_graph<VecGraph>(rng, n, n + rng() % (4 * n), 1, false), "equal weights");
    }
}

TEST_CASE("fast lexicographic shortest paths, general weights") {
    std::mt19937 rng(3);
    for (int it = 0; it < 100; it++) {
        const std::size_t n = 2 + rng() % 40;
        compare_on(random_graph<VecGraph>(rng, n, n + rng() % (3 * n), 50, false), "general");
    }
}

TEST_CASE("fast lexicographic shortest paths, disconnected simple graphs") {
    std::mt19937 rng(4);
    for (int it = 0; it < 100; it++) {
        const std::size_t n = 2 + rng() % 20;
        compare_on(random_graph<VecGraph>(rng, n, rng() % n, 3, false), "disconnected");
    }
}

/*
 * Parallel edges of the same weight made the original function loop forever: the paths through them have the same
 * list of vertices, and the comparison of two equal lists did not stop at their end. Both functions must terminate on graphs with multiple edges and self-loops, and give the distances of Boost's Dijkstra.
 */
TEST_CASE("lexicographic shortest paths, multiple edges and self-loops terminate with correct distances") {
    std::mt19937 rng(7);
    typedef graph_traits<VecGraph>::vertex_descriptor Vertex;
    typedef graph_traits<VecGraph>::edge_descriptor Edge;
    typedef std::tuple<bool, Edge> Pred;
    for (int it = 0; it < 100; it++) {
        const std::size_t n = 2 + rng() % 20;
        VecGraph g = random_graph<VecGraph>(rng, n, rng() % (3 * n), 3, true);
        auto weight = get(edge_weight, g);
        auto index_map = get(vertex_index, g);
        for (std::size_t s = 0; s < n; s++) {
            std::vector<double> d(n, (std::numeric_limits<double>::max)()), ref(n);
            std::vector<Pred> p(n, Pred(false, Edge()));
            function_property_map<parmcb::detail::VertexIndexFunctor<VecGraph, double>, Vertex, double&> dm(
                    parmcb::detail::VertexIndexFunctor<VecGraph, double>(d, index_map));
            function_property_map<parmcb::detail::VertexIndexFunctor<VecGraph, Pred>, Vertex, Pred&> pm(
                    parmcb::detail::VertexIndexFunctor<VecGraph, Pred>(p, index_map));
            dijkstra_shortest_paths(g, vertex(s, g), distance_map(make_iterator_property_map(ref.begin(), index_map)));
            for (int fn = 0; fn < 2; fn++) {
                std::fill(d.begin(), d.end(), (std::numeric_limits<double>::max)());
                std::fill(p.begin(), p.end(), Pred(false, Edge()));
                if (fn == 0)
                    parmcb::lex_dijkstra(g, weight, vertex(s, g), dm, pm);
                else
                    parmcb::lex_dijkstra_fast(g, weight, vertex(s, g), dm, pm);
                for (std::size_t v = 0; v < n; v++) {
                    INFO("function " << fn << " graph " << it << " source " << s << " vertex " << v);
                    const bool reached = (v == s) || std::get<0>(p[v]);
                    CHECK(reached == (ref[v] < (std::numeric_limits<double>::max)()));
                    if (v != s && reached) {
                        CHECK(d[v] == ref[v]);
                    }
                }
            }
        }
    }
}

TEST_CASE("fast lexicographic shortest paths, larger graphs") {
    std::mt19937 rng(5);
    // the reference is very slow, which is the reason for the fast function: keep the graphs small enough for it
    for (int it = 0; it < 3; it++) {
        const std::size_t n = 50 + rng() % 30;
        compare_on(random_graph<VecGraph>(rng, n, 3 * n, 3, false), "larger");
    }
}
