#ifndef PARMCB_SVA_DIRECTED_ISO_BS_HPP_
#define PARMCB_SVA_DIRECTED_ISO_BS_HPP_

//    Copyright (C) Dimitrios Michail 2019 - 2026.
// Distributed under the Boost Software License, Version 1.0.
//    (See accompanying file LICENSE_1_0.txt or copy at
//          https://www.boost.org/LICENSE_1_0.txt)

#include <boost/graph/adjacency_list.hpp>
#include <boost/graph/graph_traits.hpp>
#include <boost/property_map/property_map.hpp>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <list>
#include <map>
#include <memory>
#include <random>
#include <stdexcept>
#include <utility>
#include <vector>

#include <parmcb/config.hpp>
#include <parmcb/profile.hpp>
#include <parmcb/detail/combination_tree_fp.hpp>
#include <parmcb/detail/cycles.hpp>
#include <parmcb/detail/directed_index.hpp>
#include <parmcb/detail/directed_search.hpp>
#include <parmcb/detail/prime.hpp>
#include <parmcb/parmcb_sva_directed.hpp>
#include <parmcb/spvecfp.hpp>
#include <parmcb/sptrees.hpp>

namespace parmcb {

namespace detail {

/**
 * The isometric cycles of the underlying undirected graph of a directed graph, as oriented cycles.
 *
 * The algorithm needs a graph without loops and multiple edges. Between two vertices the lightest edge is kept, and
 * every other edge, and every loop, is replaced by a path of two or three edges through new vertices, with the
 * same orientation and the same total weight. The cycles of the new graph are in a bijection with the cycles of
 * the old one, with the same weights, hence a minimum cycle basis of the new graph is one of the old graph.
 * Replacing an edge by a path does not change which cycles are minimum, whereas keeping only the lightest edge
 * and adding the cycles of the others would, as a minimum basis can have a cycle through a heavier edge instead of
 * the cycle of two parallel edges.
 */
template<class Graph, class W>
struct DirectedIsometricCycles {
    typedef std::vector<std::pair<std::uint32_t, int>> Entries;

    /// the cycles sorted by weight, as edge numbers of the directed index and the coefficients
    std::vector<Entries> full;
    /// the same cycles over the coordinates of the non-forest edges only
    std::vector<Entries> coordinates;
    std::vector<W> weights;
};

/**
 * The graph without loops and multiple edges which replaces a directed graph, see DirectedIsometricCycles. Every
 * piece of an edge is an edge of the simple graph with the direction of the original edge.
 */
template<class W>
struct DirectedSimpleGraph {
    typedef boost::adjacency_list<boost::vecS, boost::vecS, boost::undirectedS, boost::no_property,
            boost::property<boost::edge_weight_t, W>> Simple;

    struct Piece {
        std::size_t from, to;  // direction of the original edge
        std::size_t original;
        W weight;
    };

    Simple simple;
    std::vector<Piece> pieces;
    std::map<std::pair<std::size_t, std::size_t>, std::size_t> piece_of;
};

template<class Graph, class W>
DirectedSimpleGraph<W> build_directed_simple_graph(const DirectedIndex<Graph> &index, const std::vector<W> &weights) {
    typedef typename DirectedSimpleGraph<W>::Piece Piece;
    DirectedSimpleGraph<W> result;
    const std::size_t n = index.num_vertices();

    /*
     * The lightest edge between every pair of vertices
     */
    std::map<std::pair<std::size_t, std::size_t>, std::size_t> representative;
    for (std::size_t i = 0; i < index.num_edges(); i++) {
        const std::size_t a = std::min(index.source_of(i), index.target_of(i));
        const std::size_t b = std::max(index.source_of(i), index.target_of(i));
        if (a == b) {
            continue;
        }
        auto it = representative.find(std::make_pair(a, b));
        if (it == representative.end()) {
            representative.emplace(std::make_pair(a, b), i);
        } else if (weights[i] < weights[it->second]) {
            it->second = i;
        }
    }

    /*
     * The edges of the simple graph. Weights are multiplied by six to be able to divide an edge into two or three
     * pieces of the same weight, also for integer weights.
     */
    std::vector<Piece> &pieces = result.pieces;
    std::size_t vertices = n;
    for (std::size_t i = 0; i < index.num_edges(); i++) {
        const std::size_t s = index.source_of(i);
        const std::size_t t = index.target_of(i);
        const W w = weights[i];
        if (s == t) {
            const std::size_t x = vertices++;
            const std::size_t y = vertices++;
            pieces.push_back(Piece { s, x, i, w * 2 });
            pieces.push_back(Piece { x, y, i, w * 2 });
            pieces.push_back(Piece { y, s, i, w * 2 });
        } else if (representative.at(std::make_pair(std::min(s, t), std::max(s, t))) == i) {
            pieces.push_back(Piece { s, t, i, w * 6 });
        } else {
            const std::size_t x = vertices++;
            pieces.push_back(Piece { s, x, i, w * 3 });
            pieces.push_back(Piece { x, t, i, w * 3 });
        }
    }

    result.simple = typename DirectedSimpleGraph<W>::Simple(vertices);
    for (std::size_t j = 0; j < pieces.size(); j++) {
        boost::add_edge(pieces[j].from, pieces[j].to, pieces[j].weight, result.simple);
        result.piece_of.emplace(std::make_pair(std::min(pieces[j].from, pieces[j].to),
                std::max(pieces[j].from, pieces[j].to)), j);
    }
    return result;
}

/**
 * The oriented cycle of the directed graph of a closed walk of the simple graph, as sorted pairs of an edge number
 * and a coefficient. All the pieces of an edge are in the cycle and have the same direction, so the edge is added
 * once.
 */
template<class Graph, class W>
std::vector<std::pair<std::uint32_t, int>> directed_cycle_of_steps(const DirectedSimpleGraph<W> &structure,
        const std::vector<std::pair<std::size_t, std::size_t>> &steps) {
    std::vector<std::pair<std::uint32_t, int>> full;
    for (const auto &s : steps) {
        const auto &piece = structure.pieces[structure.piece_of.at(std::make_pair(std::min(s.first, s.second),
                std::max(s.first, s.second)))];
        full.emplace_back(static_cast<std::uint32_t>(piece.original), piece.from == s.first ? 1 : -1);
    }
    std::sort(full.begin(), full.end());
    full.erase(std::unique(full.begin(), full.end()), full.end());
    return full;
}

/**
 * Sort the cycles by weight, with the order of the detection for cycles of the same weight, and find their
 * coordinates.
 */
template<class Graph, class W>
DirectedIsometricCycles<Graph, W> finish_directed_isometric_cycles(const DirectedIndex<Graph> &index,
        const std::vector<W> &weights, std::vector<std::vector<std::pair<std::uint32_t, int>>> all_full) {
    typedef std::vector<std::pair<std::uint32_t, int>> Entries;
    DirectedIsometricCycles<Graph, W> result;
    std::vector<W> all_weights(all_full.size());
    for (std::size_t i = 0; i < all_full.size(); i++) {
        W weight = W();
        for (const auto &entry : all_full[i]) {
            weight += weights[entry.first];
        }
        all_weights[i] = weight;
    }
    std::vector<std::size_t> order(all_full.size());
    for (std::size_t i = 0; i < order.size(); i++) {
        order[i] = i;
    }
    std::stable_sort(order.begin(), order.end(), [&all_weights](std::size_t x, std::size_t y) {
        return all_weights[x] < all_weights[y];
    });
    for (std::size_t i : order) {
        Entries coordinates;
        for (const auto &entry : all_full[i]) {
            const std::size_t coordinate = index.coordinate_of(entry.first);
            if (coordinate != DirectedIndex<Graph>::NO_COORDINATE) {
                coordinates.emplace_back(static_cast<std::uint32_t>(coordinate), entry.second);
            }
        }
        std::sort(coordinates.begin(), coordinates.end());
        result.coordinates.push_back(std::move(coordinates));
        result.full.push_back(std::move(all_full[i]));
        result.weights.push_back(all_weights[i]);
    }
    return result;
}

template<class Graph, class WeightMap, bool Parallel>
DirectedIsometricCycles<Graph, typename boost::property_traits<WeightMap>::value_type> directed_isometric_cycles(
        const DirectedIndex<Graph> &index, const std::vector<typename boost::property_traits<WeightMap>::value_type> &weights) {
    typedef typename boost::property_traits<WeightMap>::value_type W;
    typedef typename DirectedSimpleGraph<W>::Simple Simple;
    typedef typename boost::graph_traits<Simple>::edge_descriptor SimpleEdge;
    typedef typename boost::graph_traits<Simple>::vertex_descriptor SimpleVertex;

    DirectedSimpleGraph<W> structure = build_directed_simple_graph<Graph, W>(index, weights);
    const Simple &simple = structure.simple;
    auto simple_weight = boost::get(boost::edge_weight, simple);

    std::vector<std::shared_ptr<parmcb::SPTree<Simple, decltype(simple_weight)>>> trees;
    std::vector<parmcb::CandidateCycle<Simple, decltype(simple_weight)>> candidates;
    ISOCyclesBuilder<Simple, decltype(simple_weight), Parallel> builder;
    builder(simple, simple_weight, trees, candidates);

    /*
     * Walk every candidate cycle: from the root of its tree to one end of its edge, along the edge, and back.
     */
    std::vector<std::vector<std::pair<std::uint32_t, int>>> all_full;
    all_full.reserve(candidates.size());
    for (const auto &c : candidates) {
        const parmcb::SPTree<Simple, decltype(simple_weight)> &tree = *trees[c.tree()];
        const SimpleEdge e = c.edge();
        const SimpleVertex a = boost::source(e, simple);
        const SimpleVertex b = boost::target(e, simple);

        std::vector<std::pair<SimpleVertex, SimpleVertex>> up_a, up_b; // (child, parent)
        for (int side = 0; side < 2; side++) {
            SimpleVertex w = side == 0 ? a : b;
            auto &up = side == 0 ? up_a : up_b;
            auto node = tree.node(w);
            while (node->has_pred()) {
                const SimpleVertex parent = boost::opposite(node->pred(), w, simple);
                up.emplace_back(w, parent);
                w = parent;
                node = tree.node(w);
            }
        }

        std::vector<std::pair<std::size_t, std::size_t>> steps; // traversal (from, to)
        for (std::size_t i = up_a.size(); i-- > 0;) {
            steps.emplace_back(up_a[i].second, up_a[i].first);
        }
        steps.emplace_back(a, b);
        for (const auto &s : up_b) {
            steps.emplace_back(s.first, s.second);
        }
        all_full.push_back(directed_cycle_of_steps<Graph, W>(structure, steps));
    }
    return finish_directed_isometric_cycles<Graph, W>(index, weights, std::move(all_full));
}

template<class W>
struct DirectedBsRun {
    bool success = false;
    W weight = W();
    std::vector<std::size_t> chosen;
};

/**
 * One run of the algorithm modulo the prime p.
 */
template<class W, bool Parallel>
DirectedBsRun<W> mcb_directed_bs_run(const std::vector<CombinationTreeFp::Cycle> &coordinates,
        const std::vector<W> &weights, std::size_t d, std::uint32_t p, std::size_t k, std::size_t block_size,
        std::uint64_t seed) {
    typedef std::int64_t P;
    DirectedBsRun<W> run;

    PARMCB_PHASE(phase_combinations, PHASE_COMBINATIONS);
    CombinationTreeFp tree(coordinates, d, p, k, block_size, seed);
    PARMCB_PHASE_END(phase_combinations);

    std::vector<SpVecFP<P>> support;
    support.reserve(d);
    for (std::size_t i = 0; i < d; i++) {
        support.emplace_back(static_cast<P>(p));
        support.back().append(i, 1);
    }
    std::vector<std::uint32_t> dense(d, 0);

    for (std::size_t i = 0; i < d; i++) {
        PARMCB_PHASE(phase_search, PHASE_SEARCH);
        for (auto it = support[i].begin(); it != support[i].end(); ++it) {
            dense[boost::get<0>(*it)] = static_cast<std::uint32_t>(boost::get<1>(*it));
        }
        std::size_t decisions = 0;
        std::size_t found = tree.find(dense, decisions);
        PARMCB_COUNT(COUNTER_BS_DECISIONS, decisions);
        if (found == CombinationTreeFp::NOT_FOUND) {
            PARMCB_COUNT(COUNTER_BS_FALLBACKS, 1);
            found = tree.find_linear(dense);
        }
        for (auto it = support[i].begin(); it != support[i].end(); ++it) {
            dense[boost::get<0>(*it)] = 0;
        }
        PARMCB_PHASE_END(phase_search);
        if (found == CombinationTreeFp::NOT_FOUND) {
            return run; // unlucky prime, the isometric cycles are dependent modulo p
        }

        PARMCB_PHASE(phase_update, PHASE_SUPPORT_UPDATE);
        SpVecFP<P> b(static_cast<P>(p));
        for (const auto &entry : coordinates[found]) {
            P v = entry.second > 0 ? 1 : static_cast<P>(p) - 1;
            b.append(entry.first, v);
        }
        const P s = support[i] * b;
        if (s == 0) {
            return run;
        }
        const P s_inv = mod_pow<P>(s, static_cast<P>(p) - 2, static_cast<P>(p));
        const SpVecFP<P> &si = support[i];
        const P prime = static_cast<P>(p);
        for_each_index<Parallel>(i + 1, d, [&](std::size_t j) {
            const P c = (support[j] * b) % prime;
            if (c != 0) {
                PARMCB_COUNT(COUNTER_SUPPORT_UPDATES, 1);
                const P factor = (prime - (c * s_inv) % prime) % prime;
                support[j] += si * factor;
            }
        });
        PARMCB_PHASE_END(phase_update);

        run.chosen.push_back(found);
        run.weight += weights[found];
        PARMCB_COUNT(COUNTER_ITERATIONS, 1);
        PARMCB_ITERATION();
    }
    run.success = true;
    return run;
}

/**
 * The prime range of the algorithm: a random prime from [P, 2P), where P is a power of two with
 * P >= 64 * d * log2(n). The minimum basis modulo p is a minimum directed basis unless p divides the determinant of
 * a basis of the cycle space, which is at most n^(d/2) by Hadamard's inequality, hence has at most d log2(n)
 * / (2 log2 P) prime divisors of this size, and there are more than P / (2 ln 2P) primes in the range.
 */
template<class Random>
std::uint32_t random_small_prime(std::size_t d, std::size_t n, Random &random) {
    std::size_t log_n = 1;
    while ((std::size_t(1) << log_n) < n + 1) {
        log_n++;
    }
    const long double wanted = 64.0L * static_cast<long double>(d) * static_cast<long double>(log_n);
    if (wanted >= static_cast<long double>(std::uint64_t(1) << 30)) {
        throw std::invalid_argument("the cycle space is too large for the algorithm with the binary search");
    }
    std::uint64_t lo = 64;
    while (static_cast<long double>(lo) < wanted) {
        lo <<= 1;
    }
    std::uniform_int_distribution<std::uint64_t> dist(lo, 2 * lo - 1);
    while (true) {
        const std::uint64_t p = dist(random);
        if (is_prime_u64(p)) {
            return static_cast<std::uint32_t>(p);
        }
    }
}

/**
 * One run of the algorithm for the seed of the run: the runs with an unlucky prime, for which the isometric cycles
 * are dependent modulo the prime, are repeated with another prime. The run does not succeed if this happens a
 * hundred times in a row. The runs of an algorithm are independent, and a seed per run gives the same result when
 * the runs are done by several processes.
 */
template<class W, bool Parallel>
DirectedBsRun<W> mcb_directed_bs_attempts(const std::vector<CombinationTreeFp::Cycle> &coordinates,
        const std::vector<W> &weights, std::size_t d, std::size_t n, std::size_t blocks, std::size_t block_size,
        std::size_t combinations, std::uint64_t run_seed) {
    std::mt19937_64 random(run_seed);
    std::size_t depth = 1;
    while ((std::size_t(1) << depth) < blocks) {
        depth++;
    }
    for (std::size_t failures = 0; failures < 100; failures++) {
        const std::uint32_t p = random_small_prime(d, n, random);
        std::size_t k = combinations;
        if (k == 0) {
            // the failure probability of the searches of a run is at most d * (depth + 1) * p^-k <= 1/16
            k = std::max<std::size_t>(1, static_cast<std::size_t>(std::ceil(
                    std::log(16.0 * static_cast<double>(d) * static_cast<double>(depth + 1))
                            / std::log(static_cast<double>(p)))));
        }
        auto run = mcb_directed_bs_run<W, Parallel>(coordinates, weights, d, p, k, block_size, random());
        if (run.success) {
            return run;
        }
    }
    return DirectedBsRun<W>();
}

template<class Graph, class WeightMap, class CycleOutputIterator, bool Parallel>
typename boost::property_traits<WeightMap>::value_type mcb_sva_directed_iso_bs_impl(const Graph &g,
        const WeightMap &weight_map, CycleOutputIterator out, double error, std::uint64_t seed,
        std::size_t block_size, std::size_t combinations) {
    typedef typename boost::graph_traits<Graph>::edge_descriptor Edge;
    typedef typename boost::property_traits<WeightMap>::value_type W;

    if (!(error > 0.0 && error < 1.0)) {
        throw std::invalid_argument("error probability must be in (0,1)");
    }

    PARMCB_PHASE(phase_total, PHASE_TOTAL);
    PARMCB_PHASE(phase_index, PHASE_INDEX);
    DirectedIndex<Graph> index(g);
    const std::size_t d = index.cycle_space_dimension();
    auto weights = checked_weights<Graph, WeightMap>(index, weight_map);
    PARMCB_PHASE_END(phase_index);

    if (d == 0) {
        return W();
    }

    PARMCB_PHASE(phase_setup, PHASE_SETUP);
    auto isometric = directed_isometric_cycles<Graph, WeightMap, Parallel>(index, weights);
    PARMCB_COUNT(COUNTER_CANDIDATES, isometric.full.size());
    PARMCB_PHASE_END(phase_setup);

    /*
     * Every run fails with probability at most 1/8: 1/16 for the prime and 1/16 for the binary searches, and
     * every run gives a cycle basis which is not lighter than the minimum one. The lightest of the runs is
     * therefore not minimum with probability at most 8^-runs.
     */
    const std::size_t runs = std::max<std::size_t>(1,
            static_cast<std::size_t>(std::ceil(std::log(error) / std::log(0.125))));

    const std::size_t blocks = (isometric.full.size() + block_size - 1) / block_size;
    DirectedBsRun<W> best;
    {
        std::mt19937_64 master(seed);
        for (std::size_t r = 0; r < runs; r++) {
            auto run = mcb_directed_bs_attempts<W, Parallel>(isometric.coordinates, isometric.weights, d,
                    index.num_vertices(), blocks, block_size, combinations, master());
            if (!run.success) {
                throw std::runtime_error("too many unlucky primes, giving up");
            }
            if (!best.success || run.weight < best.weight) {
                best = std::move(run);
            }
        }
    }

    PARMCB_PHASE(phase_output, PHASE_OUTPUT);
    for (std::size_t j : best.chosen) {
        std::list<std::pair<Edge, int>> cycle;
        for (const auto &entry : isometric.full[j]) {
            cycle.emplace_back(index.edge(entry.first), entry.second);
        }
        *out++ = std::move(cycle);
    }
    PARMCB_PHASE_END(phase_output);
    return best.weight;
}

} // detail

/**
 * Compute a minimum directed cycle basis with the Monte Carlo algorithm of Amaldi, Iuliano, Jurkiewicz, Mehlhorn
 * and Rizzi, which searches the isometric cycles of the underlying undirected graph with a binary search over
 * random linear combinations modulo a random prime.
 *
 * The result is always a cycle basis, and it is a minimum one with probability at least 1-error. A basis which
 * is not minimum is heavier than the minimum one. The graph may have loops and multiple edges.
 *
 * @param g a directed graph with positive edge weights
 * @param weight_map the edge weights
 * @param out output iterator, receiving one std::list<std::pair<Edge,int>> per cycle, where the integer is
 *        the coefficient of the edge (+1 if traversed along its direction, -1 if against)
 * @param error upper bound of the probability of a basis which is not minimum
 * @param seed seed of the random number generator
 * @param block_size number of consecutive cycles tested one by one at the bottom of the binary tree
 * @param combinations number of random combinations per node of the tree, or zero to choose it from the error
 * @return the weight of the cycle basis
 */
template<class Graph, class WeightMap, class CycleOutputIterator>
typename boost::property_traits<WeightMap>::value_type mcb_sva_directed_iso_binary_search(const Graph &g,
        const WeightMap &weight_map, CycleOutputIterator out, double error = 1e-6, std::uint64_t seed =
                std::random_device { }(), std::size_t block_size = 16, std::size_t combinations = 0) {
    return detail::mcb_sva_directed_iso_bs_impl<Graph, WeightMap, CycleOutputIterator, false>(g, weight_map, out,
            error, seed, block_size, combinations);
}

#ifdef PARMCB_HAVE_TBB

/**
 * Parallel version of mcb_sva_directed_iso_binary_search() using TBB.
 */
template<class Graph, class WeightMap, class CycleOutputIterator>
typename boost::property_traits<WeightMap>::value_type mcb_sva_directed_iso_binary_search_tbb(const Graph &g,
        const WeightMap &weight_map, CycleOutputIterator out, double error = 1e-6, std::uint64_t seed =
                std::random_device { }(), std::size_t block_size = 16, std::size_t combinations = 0) {
    return detail::mcb_sva_directed_iso_bs_impl<Graph, WeightMap, CycleOutputIterator, true>(g, weight_map, out,
            error, seed, block_size, combinations);
}

#endif

} // parmcb

#endif
