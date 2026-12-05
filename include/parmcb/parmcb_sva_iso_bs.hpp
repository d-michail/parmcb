#ifndef PARMCB_SVA_ISO_BS_HPP_
#define PARMCB_SVA_ISO_BS_HPP_

//    Copyright (C) Dimitrios Michail 2019 - 2026.
// Distributed under the Boost Software License, Version 1.0.
//    (See accompanying file LICENSE_1_0.txt or copy at
//          https://www.boost.org/LICENSE_1_0.txt)

#include <boost/graph/graph_traits.hpp>
#include <boost/property_map/property_map.hpp>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <list>
#include <random>
#include <set>
#include <stdexcept>
#include <vector>

#include <parmcb/config.hpp>
#include <parmcb/profile.hpp>
#include <parmcb/detail/certificate.hpp>
#include <parmcb/detail/combination_tree.hpp>
#include <parmcb/detail/cycles.hpp>
#include <parmcb/detail/support_update.hpp>
#include <parmcb/forestindex.hpp>
#include <parmcb/spvecgf2.hpp>
#include <parmcb/sptrees.hpp>
#include <parmcb/util.hpp>

namespace parmcb {

namespace detail {

/**
 * The edges of the candidate cycle of a shortest path tree and a non-tree edge.
 */
template<class Graph, class WeightMap>
void expand_candidate_cycle(const Graph &g,
        const std::vector<std::shared_ptr<parmcb::SPTree<Graph, WeightMap>>> &trees,
        const CandidateCycle<Graph, WeightMap> &c, std::set<typename boost::graph_traits<Graph>::edge_descriptor> &edges) {
    typedef typename boost::graph_traits<Graph>::vertex_descriptor Vertex;
    typedef typename boost::graph_traits<Graph>::edge_descriptor Edge;

    const SPTree<Graph, WeightMap> &tree = *trees[c.tree()];
    const Edge e = c.edge();
    edges.insert(e);
    const Vertex ends[2] = { boost::source(e, g), boost::target(e, g) };
    for (const Vertex &end : ends) {
        Vertex w = end;
        auto n = tree.node(w);
        while (n->has_pred()) {
            const Edge a = n->pred();
            edges.insert(a);
            w = boost::opposite(a, w, g);
            n = tree.node(w);
        }
    }
}

/**
 * The number of random combinations per node, which bounds the failure probability of the whole algorithm by
 * error: there are dimension searches, each taking at most depth decisions, each wrong with probability 2^-k.
 */
inline std::size_t combinations_per_node(std::size_t dimension, std::size_t blocks, double error) {
    std::size_t depth = 1;
    while ((std::size_t(1) << depth) < blocks) {
        depth++;
    }
    const double n = static_cast<double>(dimension) * static_cast<double>(depth + 1) / error;
    return std::max<std::size_t>(1, static_cast<std::size_t>(std::ceil(std::log2(n))));
}

/**
 * The main loop of the algorithm of Amaldi, Iuliano, Jurkiewicz, Mehlhorn and Rizzi for undirected graphs, once the
 * isometric cycles are known and sorted by weight, with an optional certificate of optimality like
 * mcb_sva_signed_certified(). The sequential algorithm and the MPI algorithm have different ways to find the cycles.
 *
 * @param coordinates for every cycle the sorted numbers of its edges which are not in the spanning forest
 * @param cycle_weights the weights of the cycles
 * @param expand function (cycle number, std::set<Edge>&) which adds all the edges of a cycle to the set
 */
template<class Graph, class WeightType, class CycleOutputIterator, bool ParallelUsingTBB, class Expand,
        class CertificateOutputIterator>
WeightType iso_bs_loop(const ForestIndex<Graph> &forest_index,
        const std::vector<std::vector<std::uint32_t>> &coordinates, const std::vector<WeightType> &cycle_weights,
        const Expand &expand, CycleOutputIterator out, double error, std::uint64_t seed, std::size_t block_size,
        std::size_t combinations, CertificateOutputIterator certificate_out) {
    typedef typename boost::graph_traits<Graph>::edge_descriptor Edge;

    const std::size_t csd = forest_index.cycle_space_dimension();
    std::vector<SpVecGF2<std::size_t>> support;
    support.reserve(csd);
    for (std::size_t k = 0; k < csd; k++) {
        support.emplace_back(k);
    }

    PARMCB_PHASE(phase_combinations, PHASE_COMBINATIONS);
    const std::size_t blocks = (coordinates.size() + block_size - 1) / block_size;
    const std::size_t k = combinations > 0 ? combinations : combinations_per_node(csd, blocks, error);
    CombinationTree tree(coordinates, csd, k, block_size, seed);
    PARMCB_PHASE_END(phase_combinations);

    WeightType mcb_weight = WeightType();
    SupportVectorUpdater<std::vector<SpVecGF2<std::size_t>>, ParallelUsingTBB> updater(support);
    std::vector<std::uint64_t> dense(tree.words());

    for (std::size_t i = 0; i < csd; i++) {
        PARMCB_PHASE(phase_search, PHASE_SEARCH);
        std::fill(dense.begin(), dense.end(), 0);
        for (auto it = support[i].begin(); it != support[i].end(); ++it) {
            dense[*it >> 6] |= std::uint64_t(1) << (*it & 63);
        }
        std::size_t decisions = 0;
        std::size_t found = tree.find(dense, decisions);
        PARMCB_COUNT(COUNTER_BS_DECISIONS, decisions);
        if (found == CombinationTree::NOT_FOUND) {
            // a wrong decision, which is detected as the last block is scanned exactly
            PARMCB_COUNT(COUNTER_BS_FALLBACKS, 1);
            found = tree.find_linear(dense);
            if (found == CombinationTree::NOT_FOUND) {
                throw std::runtime_error("no isometric cycle is non-orthogonal to a support vector");
            }
        }
        PARMCB_PHASE_END(phase_search);

        PARMCB_PHASE(phase_update, PHASE_SUPPORT_UPDATE);
        const std::set<std::size_t> cyclek(coordinates[found].begin(), coordinates[found].end());
        updater.update(i, cyclek);
        PARMCB_PHASE_END(phase_update);

        PARMCB_PHASE(phase_output, PHASE_OUTPUT);
        std::set<Edge> edges;
        expand(found, edges);
        *out++ = std::list<Edge>(edges.begin(), edges.end());
        if (parmcb::detail::certificate_enabled<CertificateOutputIterator>::value) {
            std::set<Edge> signed_edges;
            convert_edges(support[i], std::inserter(signed_edges, signed_edges.end()), forest_index);
            *certificate_out++ = std::list<Edge>(signed_edges.begin(), signed_edges.end());
        }
        mcb_weight += cycle_weights[found];
        PARMCB_PHASE_END(phase_output);
        PARMCB_COUNT(COUNTER_ITERATIONS, 1);
        PARMCB_ITERATION();
    }
    return mcb_weight;
}

/**
 * The algorithm with the optional certificate of optimality, see mcb_sva_signed_certified().
 */
template<class Graph, class WeightMap, class CycleOutputIterator, bool ParallelUsingTBB,
        class CertificateOutputIterator = parmcb::detail::NoCertificate>
typename boost::property_traits<WeightMap>::value_type mcb_sva_iso_bs_impl(const Graph &g,
        const WeightMap &weight_map, CycleOutputIterator out, double error, std::uint64_t seed,
        std::size_t block_size, std::size_t combinations,
        CertificateOutputIterator certificate_out = CertificateOutputIterator()) {
    typedef typename boost::graph_traits<Graph>::edge_descriptor Edge;
    typedef typename boost::property_traits<WeightMap>::value_type WeightType;

    if (!(error > 0.0 && error < 1.0)) {
        throw std::invalid_argument("error probability must be in (0,1)");
    }

    PARMCB_PHASE(phase_total, PHASE_TOTAL);
    PARMCB_PHASE(phase_index, PHASE_INDEX);
    ForestIndex<Graph> forest_index(g);
    const std::size_t csd = forest_index.cycle_space_dimension();
    PARMCB_PHASE_END(phase_index);

    if (csd == 0) {
        return WeightType();
    }

    /*
     * The isometric cycles, sorted by weight
     */
    PARMCB_PHASE(phase_setup, PHASE_SETUP);
    std::vector<std::shared_ptr<parmcb::SPTree<Graph, WeightMap>>> trees;
    std::vector<parmcb::CandidateCycle<Graph, WeightMap>> cycles;
    ISOCyclesBuilder<Graph, WeightMap, ParallelUsingTBB> cycles_builder;
    cycles_builder(g, weight_map, trees, cycles);
    std::stable_sort(cycles.begin(), cycles.end(), [](const auto &a, const auto &b) {
        return a.weight() < b.weight();
    });
    PARMCB_COUNT(COUNTER_CANDIDATES, cycles.size());

    /*
     * Every cycle as its non-forest coordinates
     */
    std::vector<std::vector<std::uint32_t>> coordinates(cycles.size());
    std::vector<WeightType> cycle_weights(cycles.size());
    {
        std::set<Edge> edges;
        for (std::size_t j = 0; j < cycles.size(); j++) {
            edges.clear();
            expand_candidate_cycle<Graph, WeightMap>(g, trees, cycles[j], edges);
            for (const Edge &e : edges) {
                const std::size_t idx = forest_index(e);
                if (idx < csd) {
                    coordinates[j].push_back(static_cast<std::uint32_t>(idx));
                }
            }
            std::sort(coordinates[j].begin(), coordinates[j].end());
            cycle_weights[j] = cycles[j].weight();
        }
    }
    PARMCB_PHASE_END(phase_setup);

    auto expand = [&](std::size_t j, std::set<Edge> &edges) {
        expand_candidate_cycle<Graph, WeightMap>(g, trees, cycles[j], edges);
    };
    return iso_bs_loop<Graph, WeightType, CycleOutputIterator, ParallelUsingTBB>(forest_index, coordinates,
            cycle_weights, expand, out, error, seed, block_size, combinations, certificate_out);
}

} // detail

/**
 * Compute a minimum cycle basis of an undirected graph with the Monte Carlo algorithm of Amaldi, Iuliano,
 * Jurkiewicz, Mehlhorn and Rizzi, which searches the isometric cycles with a binary search.
 *
 * The result is always a cycle basis. It is a minimum cycle basis with probability at least 1-error. The
 * probability is only spent on the binary searches. Use mcb_sva_iso_binary_search_certified() together with
 * is_minimum_cycle_basis() to make sure of the result.
 *
 * @param g an undirected graph with positive edge weights, without multiple edges and self-loops
 * @param weight_map the edge weights
 * @param out output iterator, receiving one std::list<Edge> per cycle
 * @param error upper bound of the probability of a basis which is not minimum
 * @param seed seed of the random number generator
 * @param block_size number of consecutive cycles tested one by one at the bottom of the binary tree
 * @param combinations number of random combinations per node of the binary tree, or zero to choose it from the error
 *        probability. With fewer combinations the algorithm is faster and less reliable, but the result is still
 *        a cycle basis.
 * @return the weight of the cycle basis
 */
template<class Graph, class WeightMap, class CycleOutputIterator>
typename boost::property_traits<WeightMap>::value_type mcb_sva_iso_binary_search(const Graph &g,
        const WeightMap &weight_map, CycleOutputIterator out, double error = 1e-6, std::uint64_t seed =
                std::random_device { }(), std::size_t block_size = 16, std::size_t combinations = 0) {
    return detail::mcb_sva_iso_bs_impl<Graph, WeightMap, CycleOutputIterator, false>(g, weight_map, out, error, seed,
            block_size, combinations);
}

/**
 * The same as mcb_sva_iso_binary_search(), and in addition one support vector per cycle is written to the
 * certificate output iterator, as a std::list<Edge>. See mcb_sva_signed_certified().
 */
template<class Graph, class WeightMap, class CycleOutputIterator, class CertificateOutputIterator>
typename boost::property_traits<WeightMap>::value_type mcb_sva_iso_binary_search_certified(const Graph &g,
        const WeightMap &weight_map, CycleOutputIterator out, CertificateOutputIterator certificate_out,
        double error = 1e-6, std::uint64_t seed = std::random_device { }(), std::size_t block_size = 16,
        std::size_t combinations = 0) {
    return detail::mcb_sva_iso_bs_impl<Graph, WeightMap, CycleOutputIterator, false, CertificateOutputIterator>(g,
            weight_map, out, error, seed, block_size, combinations, certificate_out);
}

#ifdef PARMCB_HAVE_TBB

/**
 * Parallel version of mcb_sva_iso_binary_search() using TBB for the shortest path trees and the update of the
 * support vectors. It gives the same result for the same seed.
 */
template<class Graph, class WeightMap, class CycleOutputIterator>
typename boost::property_traits<WeightMap>::value_type mcb_sva_iso_binary_search_tbb(const Graph &g,
        const WeightMap &weight_map, CycleOutputIterator out, double error = 1e-6, std::uint64_t seed =
                std::random_device { }(), std::size_t block_size = 16, std::size_t combinations = 0) {
    return detail::mcb_sva_iso_bs_impl<Graph, WeightMap, CycleOutputIterator, true>(g, weight_map, out, error, seed,
            block_size, combinations);
}

template<class Graph, class WeightMap, class CycleOutputIterator, class CertificateOutputIterator>
typename boost::property_traits<WeightMap>::value_type mcb_sva_iso_binary_search_tbb_certified(const Graph &g,
        const WeightMap &weight_map, CycleOutputIterator out, CertificateOutputIterator certificate_out,
        double error = 1e-6, std::uint64_t seed = std::random_device { }(), std::size_t block_size = 16,
        std::size_t combinations = 0) {
    return detail::mcb_sva_iso_bs_impl<Graph, WeightMap, CycleOutputIterator, true, CertificateOutputIterator>(g,
            weight_map, out, error, seed, block_size, combinations, certificate_out);
}

#endif

} // parmcb

#endif
