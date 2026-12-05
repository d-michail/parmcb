#ifndef PARMCB_SVA_DIRECTED_HPP_
#define PARMCB_SVA_DIRECTED_HPP_

//    Copyright (C) Dimitrios Michail 2019 - 2026.
// Distributed under the Boost Software License, Version 1.0.
//    (See accompanying file LICENSE_1_0.txt or copy at
//          https://www.boost.org/LICENSE_1_0.txt)

#include <algorithm>
#include <cassert>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <list>
#include <random>
#include <stdexcept>
#include <utility>
#include <vector>

#include <boost/graph/graph_traits.hpp>
#include <boost/property_map/property_map.hpp>

#include <parmcb/config.hpp>
#include <parmcb/profile.hpp>
#include <parmcb/detail/directed_index.hpp>
#include <parmcb/detail/dir_cycles_dijkstra.hpp>
#include <parmcb/detail/directed_level_dijkstra.hpp>
#include <parmcb/detail/directed_search.hpp>
#include <parmcb/detail/prime.hpp>
#include <parmcb/spvecfp.hpp>

/**
 * @file
 * Minimum cycle basis of weighted directed graphs.
 *
 * A cycle of a directed graph is a cycle of the underlying undirected graph where every edge is
 * traversed either along or against its direction. A cycle is thus a vector in Q^m with a
 * coefficient +1 for edges traversed along their direction and -1 for edges traversed against it.
 * A minimum cycle basis is a basis of the cycle space over Q of minimum total weight. It is
 * computed with a randomized (Monte-Carlo) support vector algorithm: the linear algebra is done
 * modulo a randomly chosen prime p, which is the reason for the possibility of error.
 *
 * The graph may have multiple (also anti-parallel) edges and self-loops. All edge weights must
 * be positive.
 */

namespace parmcb {

namespace detail {

template<class P>
P mod_pow(P base, P exp, const P &p) {
    P result = 1;
    base %= p;
    while (exp > 0) {
        if (exp % 2 == 1) {
            result = (result * base) % p;
        }
        base = (base * base) % p;
        exp /= 2;
    }
    return result;
}

/**
 * Result of a single run with a fixed prime.
 */
template<class Edge, class W>
struct DirectedRun {
    bool success = false;
    W weight = W();
    std::vector<std::list<std::pair<Edge, int>>> cycles;
};

/**
 * Shortest cycle with non-zero residue using Dijkstra on a graph with p levels per vertex.
 */
template<bool Parallel>
struct LevelGraphKernelT {
    static const bool parallel = Parallel;

    template<class Graph, class W, class P>
    bool operator()(const DirectedIndex<Graph> &index, const std::vector<W> &weights, const std::vector<P> &x,
            const P &p, std::vector<std::pair<std::size_t, int>> &cycle, W &cycle_weight) const {
        return shortest_nonorthogonal_cycle<Parallel>(index, weights, x, p, cycle, cycle_weight);
    }
};

/**
 * Shortest cycle with non-zero residue using first and second shortest paths.
 */
template<bool Parallel>
struct PairPathsKernelT {
    static const bool parallel = Parallel;

    template<class Graph, class W, class P>
    bool operator()(const DirectedIndex<Graph> &index, const std::vector<W> &weights, const std::vector<P> &x,
            const P &p, std::vector<std::pair<std::size_t, int>> &cycle, W &cycle_weight) const {
        return shortest_nonorthogonal_cycle_pair_paths<Parallel>(index, weights, x, p, cycle, cycle_weight);
    }
};

typedef LevelGraphKernelT<false> LevelGraphKernel;
typedef PairPathsKernelT<false> PairPathsKernel;
typedef LevelGraphKernelT<true> LevelGraphKernelTbb;
typedef PairPathsKernelT<true> PairPathsKernelTbb;

template<class Graph, class WeightMap, class P, class Kernel>
DirectedRun<typename boost::graph_traits<Graph>::edge_descriptor, typename boost::property_traits<WeightMap>::value_type> mcb_sva_directed_run(
        const DirectedIndex<Graph> &index, const std::vector<typename boost::property_traits<WeightMap>::value_type> &weights,
        const P &p, const Kernel &kernel) {
    typedef typename boost::graph_traits<Graph>::edge_descriptor Edge;
    typedef typename boost::property_traits<WeightMap>::value_type W;

    DirectedRun<Edge, W> run;
    const std::size_t d = index.cycle_space_dimension();

    PARMCB_PHASE(phase_setup, PHASE_SETUP);
    /*
     * Support vectors, over the coordinates of non-forest edges.
     */
    std::vector<SpVecFP<P>> support;
    support.reserve(d);
    for (std::size_t i = 0; i < d; i++) {
        support.emplace_back(p);
        support.back().append(i, 1);
    }

    std::vector<P> x(index.num_edges(), 0);
    std::vector<std::pair<std::size_t, int>> cycle;
    PARMCB_PHASE_END(phase_setup);

    for (std::size_t i = 0; i < d; i++) {
        /*
         * Shortest cycle not orthogonal to support[i]
         */
        PARMCB_PHASE(phase_search, PHASE_SEARCH);
        for (auto it = support[i].begin(); it != support[i].end(); ++it) {
            x[index.edge_of_coordinate(boost::get<0>(*it))] = boost::get<1>(*it);
        }

        W cycle_weight = W();
        const bool found = kernel(index, weights, x, p, cycle, cycle_weight);

        for (auto it = support[i].begin(); it != support[i].end(); ++it) {
            x[index.edge_of_coordinate(boost::get<0>(*it))] = 0;
        }

        PARMCB_PHASE_END(phase_search);
        if (!found) {
            return run; // bad prime made the support vector vanish
        }
        PARMCB_PHASE(phase_update, PHASE_SUPPORT_UPDATE);

        /*
         * The cycle as a vector over the non-forest coordinates.
         */
        SpVecFP<P> b(p);
        {
            std::vector<std::pair<std::size_t, P>> entries;
            for (const auto &ce : cycle) {
                const std::size_t c = index.coordinate_of(ce.first);
                if (c != DirectedIndex<Graph>::NO_COORDINATE) {
                    P v = static_cast<P>(ce.second) % p;
                    if (v < 0)
                        v += p;
                    if (v != 0)
                        entries.emplace_back(c, v);
                }
            }
            std::sort(entries.begin(), entries.end());
            for (const auto &e : entries) {
                b.append(e.first, e.second);
            }
        }

        const P s = support[i] * b;
        if (s == 0) {
            return run; // cannot happen, as the cycle has a non-zero product mod p
        }
        const P s_inv = mod_pow<P>(s, p - 2, p);

        /*
         * Update the remaining support vectors: S_j = S_j - (<S_j,b>/<S_i,b>) S_i
         */
        const SpVecFP<P> &si = support[i];
        for_each_index<Kernel::parallel>(i + 1, d, [&](std::size_t j) {
            const P c = (support[j] * b) % p;
            if (c != 0) {
                PARMCB_COUNT(COUNTER_SUPPORT_UPDATES, 1);
                const P factor = (p - (c * s_inv) % p) % p;
                support[j] += si * factor;
            }
        });

        PARMCB_PHASE_END(phase_update);

        PARMCB_PHASE(phase_output, PHASE_OUTPUT);
        std::list<std::pair<Edge, int>> out_cycle;
        for (const auto &ce : cycle) {
            out_cycle.emplace_back(index.edge(ce.first), ce.second);
        }
        run.cycles.push_back(std::move(out_cycle));
        run.weight += cycle_weight;
        PARMCB_PHASE_END(phase_output);
        PARMCB_COUNT(COUNTER_ITERATIONS, 1);
        PARMCB_ITERATION();
    }

    run.success = true;
    return run;
}

template<class Graph, class WeightMap>
std::vector<typename boost::property_traits<WeightMap>::value_type> checked_weights(const DirectedIndex<Graph> &index,
        const WeightMap &weight_map) {
    typedef typename boost::property_traits<WeightMap>::value_type W;
    std::vector<W> weights(index.num_edges());
    for (std::size_t i = 0; i < index.num_edges(); i++) {
        weights[i] = boost::get(weight_map, index.edge(i));
        if (!(weights[i] > W())) {
            throw std::invalid_argument("edge weights must be positive");
        }
    }
    return weights;
}

template<class Kernel, class Graph, class WeightMap, class CycleOutputIterator, class P>
typename boost::property_traits<WeightMap>::value_type mcb_directed_fixed_prime_impl(const Graph &g,
        const WeightMap &weight_map, CycleOutputIterator out, const P &p) {
    validate_prime(p);

    PARMCB_PHASE(phase_total, PHASE_TOTAL);
    PARMCB_PHASE(phase_index, PHASE_INDEX);
    DirectedIndex<Graph> index(g);
    auto weights = checked_weights(index, weight_map);
    PARMCB_PHASE_END(phase_index);

    auto run = mcb_sva_directed_run<Graph, WeightMap, P, Kernel>(index, weights, p, Kernel());
    if (!run.success) {
        throw std::runtime_error("unlucky prime number, try again with a different one");
    }
    for (auto &c : run.cycles) {
        *out++ = std::move(c);
    }
    return run.weight;
}

/**
 * The algorithm with a prime of the user, which may be of an unsigned type, see ArithmeticPrime.
 */
template<class Kernel, class Graph, class WeightMap, class CycleOutputIterator, class P>
typename boost::property_traits<WeightMap>::value_type mcb_directed_fixed_prime(const Graph &g,
        const WeightMap &weight_map, CycleOutputIterator out, const P &p) {
    return mcb_directed_fixed_prime_impl<Kernel>(g, weight_map, out, ArithmeticPrime<P>::convert(p));
}

/**
 * The repetitions of the randomized algorithm with the integer type P used for the modular arithmetic.
 */
template<class Kernel, class Graph, class WeightMap, class P>
DirectedRun<typename boost::graph_traits<Graph>::edge_descriptor, typename boost::property_traits<WeightMap>::value_type> mcb_directed_monte_carlo_with(
        const DirectedIndex<Graph> &index, const std::vector<typename boost::property_traits<WeightMap>::value_type> &weights,
        double error, std::uint64_t seed) {
    typedef typename boost::graph_traits<Graph>::edge_descriptor Edge;
    typedef typename boost::property_traits<WeightMap>::value_type W;

    const std::size_t d = index.cycle_space_dimension();
    const int times = static_cast<int>(std::ceil(std::log(error) / std::log(0.375)));
    std::mt19937_64 random(seed);

    DirectedRun<Edge, W> best;
    int successes = 0;
    int consecutive_failures = 0;
    while (successes < times) {
        const P p = random_prime<P>(d, random);
        auto run = mcb_sva_directed_run<Graph, WeightMap, P, Kernel>(index, weights, p, Kernel());
        if (!run.success) {
            // unlucky prime, does not count as a run. Unlucky primes are rare, so
            // repeated failures indicate a problem instead of bad luck.
            if (++consecutive_failures >= 100) {
                throw std::runtime_error("too many unlucky primes, giving up");
            }
            continue;
        }
        consecutive_failures = 0;
        successes++;
        if (!best.success || run.weight < best.weight) {
            best = std::move(run);
        }
    }
    return best;
}

template<class Kernel, class Graph, class WeightMap, class CycleOutputIterator, class P>
typename boost::property_traits<WeightMap>::value_type mcb_directed_monte_carlo(const Graph &g,
        const WeightMap &weight_map, CycleOutputIterator out, double error, std::uint64_t seed) {
    typedef typename boost::property_traits<WeightMap>::value_type W;

    if (!(error > 0.0 && error < 1.0)) {
        throw std::invalid_argument("error probability must be in (0,1)");
    }

    PARMCB_PHASE(phase_total, PHASE_TOTAL);
    PARMCB_PHASE(phase_index, PHASE_INDEX);
    DirectedIndex<Graph> index(g);
    const std::size_t d = index.cycle_space_dimension();
    auto weights = checked_weights(index, weight_map);
    PARMCB_PHASE_END(phase_index);
    if (d == 0) {
        return W();
    }

    /*
     * The error probability holds for primes chosen from a range which grows with the cycle space. If it fits
     * in the requested integer type use that type, which is the fastest. Otherwise compute with 128-bit
     * integers. The prime chosen is the same in both cases, hence also the result.
     */
    typedef typename ArithmeticPrime<P>::type SignedP;
    auto best = desired_prime_range_fits<SignedP>(d) ?
            mcb_directed_monte_carlo_with<Kernel, Graph, WeightMap, SignedP>(index, weights, error, seed) :
            mcb_directed_monte_carlo_with<Kernel, Graph, WeightMap, WideInt>(index, weights, error, seed);

    for (auto &c : best.cycles) {
        *out++ = std::move(c);
    }
    return best.weight;
}

} // detail

/**
 * Compute a directed minimum cycle basis using a given prime number.
 *
 * The result is a cycle basis. It is a minimum cycle basis unless the prime was unlucky, in which
 * case the basis might be heavier than a minimum one. If the prime is so unlucky that the
 * algorithm cannot complete, an exception is thrown.
 *
 * The shortest cycle which is not orthogonal to a support vector is found with Dijkstra on a graph
 * having p levels per vertex.
 *
 * @param g a directed graph with positive edge weights
 * @param weight_map the edge weights
 * @param out output iterator, receiving one std::list<std::pair<Edge,int>> per cycle, where the integer
 *        is the coefficient of the edge (+1 if traversed along its direction, -1 if against)
 * @param p a prime number, with p >= d^2 where d is the dimension of the cycle space, and p^2 fitting in P. An
 *        exception is thrown if p is not a prime number, or if p^2 does not fit in P (checked for integer
 *        types of up to 128 bits).
 * @return the weight of the cycle basis
 */
template<class Graph, class WeightMap, class CycleOutputIterator, class P = std::int64_t>
typename boost::property_traits<WeightMap>::value_type mcb_sva_directed_fixed_prime(const Graph &g,
        const WeightMap &weight_map, CycleOutputIterator out, const P &p) {
    return detail::mcb_directed_fixed_prime<detail::LevelGraphKernel>(g, weight_map, out, p);
}

/**
 * Compute a directed minimum cycle basis with a randomized Monte-Carlo algorithm.
 *
 * The algorithm is executed ceil(log(error)/log(3/8)) times with independently chosen random primes
 * and the lightest basis is returned. The probability that the result is not a minimum cycle basis is
 * at most error.
 *
 * Running time is O(m^3 + m n^2 log n) up to the cost of the arithmetic modulo p.
 *
 * The arithmetic modulo a prime p uses the signed integer type P, which must be able to hold p^2. The primes are
 * chosen from a range of size about 128 d^2 log d, where d is the dimension of the cycle space, which is what
 * the bound on the error probability needs. With the default 64-bit type this fits up to d of about 2500. For
 * larger cycle spaces 128-bit integers are used automatically, which is slower but keeps the error probability.
 * The result does not depend on which integer type was used.
 *
 * @param g a directed graph with positive edge weights
 * @param weight_map the edge weights
 * @param out output iterator, receiving one std::list<std::pair<Edge,int>> per cycle, where the integer
 *        is the coefficient of the edge (+1 if traversed along its direction, -1 if against)
 * @param error the acceptable error probability, in (0,1)
 * @param seed seed of the random number generator
 * @return the weight of the minimum cycle basis
 */
template<class Graph, class WeightMap, class CycleOutputIterator, class P = std::int64_t>
typename boost::property_traits<WeightMap>::value_type mcb_sva_directed(const Graph &g, const WeightMap &weight_map,
        CycleOutputIterator out, double error = 0.375, std::uint64_t seed = std::random_device { }()) {
    return detail::mcb_directed_monte_carlo<detail::LevelGraphKernel, Graph, WeightMap, CycleOutputIterator, P>(g,
            weight_map, out, error, seed);
}

#ifdef PARMCB_HAVE_TBB

/**
 * Parallel version of mcb_sva_directed_fixed_prime, using TBB. Gives exactly the same result.
 */
template<class Graph, class WeightMap, class CycleOutputIterator, class P = std::int64_t>
typename boost::property_traits<WeightMap>::value_type mcb_sva_directed_fixed_prime_tbb(const Graph &g,
        const WeightMap &weight_map, CycleOutputIterator out, const P &p) {
    return detail::mcb_directed_fixed_prime<detail::LevelGraphKernelTbb>(g, weight_map, out, p);
}

/**
 * Parallel version of mcb_sva_directed, using TBB. Gives exactly the same result for the same seed.
 */
template<class Graph, class WeightMap, class CycleOutputIterator, class P = std::int64_t>
typename boost::property_traits<WeightMap>::value_type mcb_sva_directed_tbb(const Graph &g, const WeightMap &weight_map,
        CycleOutputIterator out, double error = 0.375, std::uint64_t seed = std::random_device { }()) {
    return detail::mcb_directed_monte_carlo<detail::LevelGraphKernelTbb, Graph, WeightMap, CycleOutputIterator, P>(g,
            weight_map, out, error, seed);
}

#endif

} // parmcb

#endif
