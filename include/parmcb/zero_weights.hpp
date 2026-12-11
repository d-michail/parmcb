#ifndef PARMCB_ZERO_WEIGHTS_HPP_
#define PARMCB_ZERO_WEIGHTS_HPP_

//    Copyright (C) Dimitrios Michail 2019 - 2026.
// Distributed under the Boost Software License, Version 1.0.
//    (See accompanying file LICENSE_1_0.txt or copy at
//          https://www.boost.org/LICENSE_1_0.txt)

/*
 * Support for zero weight edges, by contracting a spanning forest of the zero weight edges.
 *
 * Let F be a spanning forest of the subgraph of the zero weight edges of G, and G' = G/F. The restriction of a cycle
 * space vector of G to the edges outside F is a vector of the cycle space of G', and conversely a vector of G' extends
 * in a unique way to F (in a tree the flow is determined from the leaves). This is a linear isomorphism, over GF(2)
 * for undirected graphs and over Q for directed ones, and since F has zero weight it preserves weights. A simple cycle
 * of G' lifts to a simple cycle of G, by adding the tree paths inside the contracted vertices. Conversely a simple
 * cycle of G restricts to a closed walk of G', which splits into simple cycles of the same total weight. Thus the
 * minimum cycle bases of G and G' have the same weight, and the lifts of a minimum cycle basis of G' form one of G.
 *
 * The edges outside F which become self loops of G' are cycles on their own, they are separated from the rest of the
 * cycle space. Those of weight zero are always output directly.
 */

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <iterator>
#include <list>
#include <stdexcept>
#include <type_traits>
#include <unordered_set>
#include <utility>
#include <vector>

#include <boost/graph/adjacency_list.hpp>
#include <boost/graph/graph_traits.hpp>
#include <boost/property_map/property_map.hpp>

namespace parmcb {

/**
 * The graph which is given to the algorithm after the zero weight edges are contracted.
 */
enum class reduced_graph {
    /**
     * Self loops of positive weight and parallel edges are kept, for algorithms which support them (the directed
     * ones, the approximate ones). Self loops of weight zero are never passed to the algorithm.
     */
    multigraph,
    /**
     * No self loops and no parallel edges (also no antiparallel ones), as the exact undirected weighted algorithms
     * need. Self loops are output directly as cycles and every parallel edge is subdivided by a new vertex, with half
     * of the weight on each of the two edges.
     */
    simple
};

namespace detail {

template<class Graph, bool Directed>
class ZeroWeightReduction {
public:
    typedef typename boost::graph_traits<Graph>::edge_descriptor Edge;
    typedef boost::adjacency_list<boost::vecS, boost::vecS,
            typename std::conditional<Directed, boost::directedS, boost::undirectedS>::type, boost::no_property,
            boost::property<boost::edge_weight_t, double, boost::property<boost::edge_index_t, std::size_t>>> ReducedGraph;
    typedef typename std::conditional<Directed, std::list<std::pair<Edge, int>>, std::list<Edge>>::type Cycle;

    template<class WeightMap>
    ZeroWeightReduction(const Graph &g, const WeightMap &weight_map, reduced_graph mode) {
        auto vertex_index = boost::get(boost::vertex_index, g);
        n = boost::num_vertices(g);

        auto range = boost::edges(g);
        for (auto it = range.first; it != range.second; ++it) {
            const double w = static_cast<double>(boost::get(weight_map, *it));
            if (!(w >= 0.0) || std::isinf(w)) {
                throw std::invalid_argument("edge weights must be non-negative and finite");
            }
            edges.push_back(*it);
            src.push_back(static_cast<std::size_t>(vertex_index[boost::source(*it, g)]));
            dst.push_back(static_cast<std::size_t>(vertex_index[boost::target(*it, g)]));
            weight.push_back(w);
        }
        m = edges.size();

        build_forest();
        build_reduced_graph(mode);

        // scratch space of the lifting, always restored to the initial state
        parity.assign(n, 0);
        vertex_mark.assign(n, 0);
        inc0.assign(n, NONE);
        inc1.assign(n, NONE);
        edge_mark.assign(m, 0);
        edge_sign.assign(m, 0);
        forest_toggle.assign(m, 0);
    }

    template<class Algorithm, class Out>
    double run(Algorithm &algorithm, Out &out) {
        total = 0.0;
        for (std::size_t id : loop_edges) {
            std::vector<std::size_t> ids { id };
            std::vector<int> signs { 1 };
            lift(ids, signs, out);
        }
        if (boost::num_edges(reduced) > 0) {
            // the weight map comes from the non-const graph, as the type which the approximate algorithms expect
            const ReducedGraph &rg = reduced;
            auto weights = boost::get(boost::edge_weight, reduced);
            LiftingCollector<Out> collector(*this, out);
            algorithm(rg, weights, std::back_inserter(collector));
        }
        return total;
    }

private:
    static constexpr std::size_t NONE = static_cast<std::size_t>(-1);

    /*
     * The container behind the back insert iterator which is given to the algorithm (some algorithms need a real
     * back insert iterator, and collect cycles in a default constructed container of the same type). Every cycle of
     * the reduced graph which is pushed is lifted to the original graph on the spot. A default constructed collector
     * is a plain container.
     */
    template<class Out>
    class LiftingCollector {
    public:
        typedef typename std::conditional<Directed,
                std::list<std::pair<typename ReducedGraph::edge_descriptor, int>>,
                std::list<typename ReducedGraph::edge_descriptor>>::type value_type;
        typedef typename std::vector<value_type>::const_iterator const_iterator;
        typedef const_iterator iterator;

        LiftingCollector() :
                reduction(nullptr), out(nullptr) {
        }
        LiftingCollector(ZeroWeightReduction &reduction, Out &out) :
                reduction(&reduction), out(&out) {
        }

        void push_back(const value_type &cycle) {
            if (reduction)
                reduction->accept(cycle, *out);
            else
                items.push_back(cycle);
        }
        void push_back(value_type &&cycle) {
            if (reduction)
                reduction->accept(cycle, *out);
            else
                items.push_back(std::move(cycle));
        }
        const_iterator begin() const {
            return items.begin();
        }
        const_iterator end() const {
            return items.end();
        }

    private:
        ZeroWeightReduction *reduction;
        Out *out;
        std::vector<value_type> items;
    };

    std::size_t find(std::size_t x) {
        while (uf[x] != x) {
            uf[x] = uf[uf[x]];
            x = uf[x];
        }
        return x;
    }

    void build_forest() {
        uf.resize(n);
        for (std::size_t v = 0; v < n; v++)
            uf[v] = v;
        in_forest.assign(m, false);
        std::vector<std::vector<std::pair<std::size_t, std::size_t>>> adj(n);
        for (std::size_t i = 0; i < m; i++) {
            if (weight[i] != 0.0)
                continue;
            std::size_t a = find(src[i]), b = find(dst[i]);
            if (a != b) {
                uf[a] = b;
                in_forest[i] = true;
                adj[src[i]].push_back( { dst[i], i });
                adj[dst[i]].push_back( { src[i], i });
            }
        }

        // contracted vertex of every vertex
        std::vector<std::size_t> root_id(n, NONE);
        comp.assign(n, 0);
        n_comp = 0;
        for (std::size_t v = 0; v < n; v++) {
            std::size_t r = find(v);
            if (root_id[r] == NONE)
                root_id[r] = n_comp++;
            comp[v] = root_id[r];
        }

        // root every tree of the forest
        fparent.assign(n, NONE);
        fedge.assign(n, NONE);
        fdepth.assign(n, 0);
        std::vector<bool> visited(n, false);
        std::vector<std::size_t> queue;
        for (std::size_t r = 0; r < n; r++) {
            if (visited[r])
                continue;
            visited[r] = true;
            fparent[r] = r;
            queue.assign(1, r);
            for (std::size_t head = 0; head < queue.size(); head++) {
                std::size_t u = queue[head];
                for (const auto &nb : adj[u]) {
                    if (visited[nb.first])
                        continue;
                    visited[nb.first] = true;
                    fparent[nb.first] = u;
                    fedge[nb.first] = nb.second;
                    fdepth[nb.first] = fdepth[u] + 1;
                    queue.push_back(nb.first);
                }
            }
        }
    }

    void add_reduced_edge(std::size_t u, std::size_t v, double w, std::size_t original) {
        const std::size_t rid = reduced_original.size();
        reduced_original.push_back(original);
        boost::add_edge(u, v, boost::property<boost::edge_weight_t, double,
                boost::property<boost::edge_index_t, std::size_t>>(w, rid), reduced);
    }

    void build_reduced_graph(reduced_graph mode) {
        for (std::size_t c = 0; c < n_comp; c++)
            boost::add_vertex(reduced);
        std::unordered_set<std::uint64_t> used;
        for (std::size_t i = 0; i < m; i++) {
            if (in_forest[i])
                continue;
            const std::size_t u = comp[src[i]], v = comp[dst[i]];
            if (u == v) {
                if (weight[i] == 0.0 || mode == reduced_graph::simple)
                    loop_edges.push_back(i);
                else
                    add_reduced_edge(u, v, weight[i], i);
                continue;
            }
            if (mode == reduced_graph::simple) {
                const std::uint64_t key = static_cast<std::uint64_t>(std::min(u, v)) * n_comp + std::max(u, v);
                if (!used.insert(key).second) {
                    const std::size_t x = boost::add_vertex(reduced);
                    add_reduced_edge(u, x, weight[i] / 2.0, i);
                    add_reduced_edge(x, v, weight[i] / 2.0, i);
                    continue;
                }
            }
            add_reduced_edge(u, v, weight[i], i);
        }
    }

    /*
     * A cycle of the reduced graph, as given by the algorithm.
     */
    template<class C, class Out>
    void accept(const C &cycle, Out &out) {
        auto index = boost::get(boost::edge_index, reduced);
        std::vector<std::size_t> ids;
        std::vector<int> signs;
        for (const auto &item : cycle) {
            const auto &e = edge_of(item, DirectedTag());
            const std::size_t original = reduced_original[index[e]];
            if (edge_mark[original])
                continue; // the second half of a subdivided edge
            edge_mark[original] = 1;
            ids.push_back(original);
            signs.push_back(sign_of(item, DirectedTag()));
        }
        for (std::size_t id : ids)
            edge_mark[id] = 0;
        lift(ids, signs, out);
    }

    typedef std::integral_constant<bool, Directed> DirectedTag;

    template<class Item>
    static const typename ReducedGraph::edge_descriptor& edge_of(const Item &item, std::true_type) {
        return item.first;
    }
    template<class Item>
    static const typename ReducedGraph::edge_descriptor& edge_of(const Item &item, std::false_type) {
        return item;
    }
    template<class Item>
    static int sign_of(const Item &item, std::true_type) {
        return item.second;
    }
    template<class Item>
    static int sign_of(const Item &, std::false_type) {
        return 1;
    }

    void toggle_path(std::size_t a, std::size_t b) {
        while (a != b) {
            if (fdepth[a] < fdepth[b])
                std::swap(a, b);
            const std::size_t e = fedge[a];
            if (e == NONE)
                throw std::logic_error("zero weight reduction: the endpoints are in different trees");
            forest_toggle[e] ^= 1;
            toggled.push_back(e);
            a = fparent[a];
        }
    }

    void add_incidence(std::size_t v, std::size_t e) {
        if (inc0[v] == NONE) {
            inc0[v] = e;
            incident.push_back(v);
        } else if (inc1[v] == NONE) {
            inc1[v] = e;
        } else {
            throw std::logic_error("zero weight reduction: the lifted cycle is not simple");
        }
    }

    static void append(std::list<Edge> &cycle, const Edge &e, int) {
        cycle.push_back(e);
    }
    static void append(std::list<std::pair<Edge, int>> &cycle, const Edge &e, int sign) {
        cycle.push_back(std::make_pair(e, sign));
    }

    /*
     * Lift a simple cycle of the reduced graph, given by the edges of the original graph outside the forest and (for
     * directed graphs) their coefficients, to a simple cycle of the original graph, and output it.
     */
    template<class Out>
    void lift(const std::vector<std::size_t> &ids, const std::vector<int> &signs, Out &out) {
        // the vertices with odd degree, which have to be connected by paths of the forest
        std::vector<std::size_t> touched;
        for (std::size_t id : ids) {
            for (std::size_t v : { src[id], dst[id] }) {
                if (!vertex_mark[v]) {
                    vertex_mark[v] = 1;
                    touched.push_back(v);
                }
                parity[v] ^= 1;
            }
        }
        std::vector<std::size_t> odd;
        for (std::size_t v : touched) {
            if (parity[v])
                odd.push_back(v);
            parity[v] = 0;
            vertex_mark[v] = 0;
        }
        std::sort(odd.begin(), odd.end(), [this](std::size_t a, std::size_t b) {
            return comp[a] != comp[b] ? comp[a] < comp[b] : a < b;
        });
        if (odd.size() % 2 != 0)
            throw std::logic_error("zero weight reduction: odd number of odd vertices");
        toggled.clear();
        for (std::size_t i = 0; i < odd.size(); i += 2) {
            if (comp[odd[i]] != comp[odd[i + 1]])
                throw std::logic_error("zero weight reduction: the cycle is not closed in the reduced graph");
            toggle_path(odd[i], odd[i + 1]);
        }

        std::vector<std::size_t> all(ids);
        for (std::size_t e : toggled) {
            if (forest_toggle[e]) {
                forest_toggle[e] = 0;
                all.push_back(e);
            }
        }

        // order the edges as a walk
        incident.clear();
        for (std::size_t e : all) {
            add_incidence(src[e], e);
            if (dst[e] != src[e])
                add_incidence(dst[e], e);
            else
                inc1[src[e]] = e;
        }
        for (std::size_t i = 0; i < ids.size(); i++)
            edge_sign[ids[i]] = signs[i];

        Cycle cycle;
        std::vector<int> walk_sign;
        std::vector<std::size_t> walk_edge;
        const std::size_t start = ids[0];
        std::size_t e = start, x = src[start];
        do {
            const bool forward = src[e] == x;
            const std::size_t y = forward ? dst[e] : src[e];
            walk_edge.push_back(e);
            walk_sign.push_back(forward ? 1 : -1);
            const std::size_t next = inc0[y] == e ? inc1[y] : inc0[y];
            x = y;
            e = next;
        } while (e != start && walk_edge.size() <= all.size());
        const bool closed = e == start && walk_edge.size() == all.size();

        // the direction of the walk follows the first edge of the cycle of the algorithm
        const bool reverse = Directed && signs[0] < 0;
        bool consistent = closed;
        for (std::size_t i = 0; i < walk_edge.size() && consistent; i++) {
            const int expected = edge_sign[walk_edge[i]];
            const int actual = reverse ? -walk_sign[i] : walk_sign[i];
            if (Directed && expected != 0 && expected != actual)
                consistent = false;
        }

        double w = 0.0;
        for (std::size_t id : all) {
            w += weight[id];
            edge_sign[id] = 0;
        }
        for (std::size_t v : incident) {
            inc0[v] = NONE;
            inc1[v] = NONE;
        }
        if (!consistent)
            throw std::logic_error("zero weight reduction: the lifted cycle is not consistent");

        if (!reverse) {
            for (std::size_t i = 0; i < walk_edge.size(); i++)
                append(cycle, edges[walk_edge[i]], walk_sign[i]);
        } else {
            for (std::size_t i = walk_edge.size(); i-- > 0;)
                append(cycle, edges[walk_edge[i]], -walk_sign[i]);
        }
        total += w;
        *out = std::move(cycle);
        ++out;
    }

    std::size_t n = 0, m = 0, n_comp = 0;
    std::vector<Edge> edges;
    std::vector<std::size_t> src, dst;
    std::vector<double> weight;

    std::vector<std::size_t> uf, comp;
    std::vector<bool> in_forest;
    std::vector<std::size_t> fparent, fedge, fdepth;

    ReducedGraph reduced;
    std::vector<std::size_t> reduced_original; // edge of the original graph of every edge of the reduced graph
    std::vector<std::size_t> loop_edges;       // loops which are output directly

    std::vector<char> parity, vertex_mark, edge_mark, forest_toggle;
    std::vector<int> edge_sign;
    std::vector<std::size_t> inc0, inc1, incident, toggled;
    double total = 0.0;
};

template<class Graph, bool Directed>
constexpr std::size_t ZeroWeightReduction<Graph, Directed>::NONE;

} // detail

/**
 * Compute a minimum cycle basis (or an approximation of it, depending on the algorithm) of an undirected graph with
 * zero weight edges, by contracting a spanning forest of the zero weight edges and running the algorithm on the
 * result. The graph may have self loops and parallel edges.
 *
 * The cycles are output as std::list<Edge> of the edges of the original graph, in the order of a walk. The order
 * of the cycles is not necessarily by weight: cycles of weight zero come first.
 *
 * @param g an undirected graph with a vertex index
 * @param weight_map non-negative finite edge weights
 * @param out output iterator for the cycles, each one a std::list<Edge>
 * @param algorithm a callable which is invoked as algorithm(reduced_graph, reduced_weight_map, reduced_output),
 *        for example [](const auto &h, const auto &w, auto o) { return parmcb::mcb_sva_signed(h, w, o); }. The
 *        reduced graph is an adjacency_list with positive double weights. The algorithm has to output the cycles to
 *        the iterator as lists of edges, and has to support the graph given by the mode (see reduced_graph). The exact
 *        undirected weighted algorithms require reduced_graph::simple.
 * @param mode the kind of reduced graph
 * @return the weight of the cycle basis, computed with the original weights
 * @throws std::invalid_argument if a weight is negative, infinite or NaN
 */
template<class Graph, class WeightMap, class CycleOutputIterator, class Algorithm>
double mcb_with_zero_weights(const Graph &g, const WeightMap &weight_map, CycleOutputIterator out,
        Algorithm algorithm, reduced_graph mode = reduced_graph::multigraph) {
    detail::ZeroWeightReduction<Graph, false> reduction(g, weight_map, mode);
    return reduction.run(algorithm, out);
}

/**
 * Compute a minimum cycle basis (or an approximation of it) of a directed graph with zero weight edges. As
 * mcb_with_zero_weights, but the cycles are output as std::list<std::pair<Edge, int>> with the coefficient of
 * every edge, +1 if the edge is traversed along its direction in the walk and -1 against it. The algorithm is
 * given a directed reduced graph and has to output cycles of the same kind.
 */
template<class Graph, class WeightMap, class CycleOutputIterator, class Algorithm>
double mcb_dir_with_zero_weights(const Graph &g, const WeightMap &weight_map, CycleOutputIterator out,
        Algorithm algorithm, reduced_graph mode = reduced_graph::multigraph) {
    detail::ZeroWeightReduction<Graph, true> reduction(g, weight_map, mode);
    return reduction.run(algorithm, out);
}

} // parmcb

#endif
