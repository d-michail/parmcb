#ifndef PARMCB_MPI_ISOMETRIC_CYCLES_HPP_
#define PARMCB_MPI_ISOMETRIC_CYCLES_HPP_

//    Copyright (C) Dimitrios Michail 2019 - 2026.
// Distributed under the Boost Software License, Version 1.0.
//    (See accompanying file LICENSE_1_0.txt or copy at
//          https://www.boost.org/LICENSE_1_0.txt)

#include <boost/graph/graph_traits.hpp>
#include <boost/property_map/property_map.hpp>

#include <boost/mpi/collectives.hpp>
#include <boost/mpi/communicator.hpp>

#include <algorithm>
#include <climits>
#include <cstddef>
#include <cstdint>
#include <map>
#include <memory>
#include <stdexcept>
#include <vector>

#include <parmcb/config.hpp>
#include <parmcb/profile.hpp>
#include <parmcb/sptrees.hpp>

#ifdef PARMCB_HAVE_TBB
#include <tbb/blocked_range.h>
#include <tbb/parallel_for.h>
#endif

namespace parmcb {

namespace mpi_detail {

/**
 * The isometric cycles of a graph, as closed walks. The cycles are in the same order as the ones of the sequential
 * detection, that is by the vertex of their tree and then by their edge.
 */
template<class WeightType>
struct IsometricCycleWalks {
    /// the steps of the cycle j are in [offsets[j], offsets[j+1]), as vertex numbers from and to
    std::vector<std::size_t> offsets;
    std::vector<std::uint32_t> from;
    std::vector<std::uint32_t> to;
    std::vector<WeightType> weights;

    std::size_t size() const {
        return weights.size();
    }
};

/**
 * Run a function for 0..count-1, in parallel if requested and TBB is available.
 */
template<bool Parallel, class F>
void for_each_tree(std::size_t count, const F &f) {
#ifdef PARMCB_HAVE_TBB
    if (Parallel && count > 1) {
        tbb::parallel_for(tbb::blocked_range<std::size_t>(0, count), [&f](const tbb::blocked_range<std::size_t> &r) {
            for (std::size_t i = r.begin(); i != r.end(); ++i)
                f(i);
        });
        return;
    }
#endif
    for (std::size_t i = 0; i < count; i++)
        f(i);
}

/**
 * Find the isometric cycles of a graph without loops and multiple edges with the processes of a communicator, which
 * must all call this function with the same graph. The shortest path trees of the vertices are divided into blocks of
 * consecutive vertices, and every process builds the trees of its block. The processes share the first vertex of
 * every shortest path, which is a table with a number per pair of vertices, hence a memory of n^2 numbers. They find
 * the representations of the cycles of their trees and the representation which is linked to each, and the root
 * puts together the representations of the same cycle. The process which has the tree of a cycle finds its edges.
 *
 * The result is only available at the process of rank 0, and is the same as the one of the sequential detection.
 */
template<class Graph, class WeightMap, bool Parallel>
IsometricCycleWalks<typename boost::property_traits<WeightMap>::value_type> distributed_isometric_cycles(
        const Graph &g, const WeightMap &weight_map, boost::mpi::communicator &world) {
    typedef typename boost::graph_traits<Graph>::vertex_descriptor Vertex;
    typedef typename boost::graph_traits<Graph>::edge_descriptor Edge;
    typedef typename boost::property_traits<WeightMap>::value_type WeightType;
    typedef parmcb::SPTree<Graph, WeightMap> Tree;
    const std::uint32_t NONE = static_cast<std::uint32_t>(-1);
    const std::uint64_t NO_KEY = static_cast<std::uint64_t>(-1);

    IsometricCycleWalks<WeightType> result;
    result.offsets.push_back(0);

    const auto index_map = boost::get(boost::vertex_index, g);
    const std::size_t n = boost::num_vertices(g);
    const int ranks = world.size();
    const int rank = world.rank();
    if (n == 0) {
        return result;
    }
    if (n * n > static_cast<std::size_t>(INT_MAX) * static_cast<std::size_t>(1)) {
        throw std::invalid_argument("the graph is too large for the table of shortest paths of the MPI algorithm");
    }

    std::vector<Vertex> vertex_of(n);
    {
        typename boost::graph_traits<Graph>::vertex_iterator vi, viend;
        for (boost::tie(vi, viend) = boost::vertices(g); vi != viend; ++vi) {
            vertex_of[index_map[*vi]] = *vi;
        }
    }
    std::vector<Edge> edges;
    std::map<Edge, std::size_t> edge_number;
    {
        typename boost::graph_traits<Graph>::edge_iterator ei, eiend;
        for (boost::tie(ei, eiend) = boost::edges(g); ei != eiend; ++ei) {
            edge_number.emplace(*ei, edges.size());
            edges.push_back(*ei);
        }
    }
    const std::size_t m = edges.size();

    // the block of trees of every process
    auto block_begin = [&](int r) {
        return n * static_cast<std::size_t>(r) / static_cast<std::size_t>(ranks);
    };
    const std::size_t lo = block_begin(rank);
    const std::size_t hi = block_begin(rank + 1);

    /*
     * The trees of the block, and the first vertex of the paths of all the trees
     */
    PARMCB_PHASE(phase_setup, PHASE_SETUP);
    std::vector<std::shared_ptr<Tree>> trees(hi - lo);
    std::vector<std::uint32_t> local_first((hi - lo) * n, NONE);
    for_each_tree<Parallel>(hi - lo, [&](std::size_t t) {
        trees[t] = std::make_shared<Tree>(lo + t, g, index_map, weight_map, vertex_of[lo + t]);
        for (std::size_t v = 0; v < n; v++) {
            if (trees[t]->node(vertex_of[v]) != nullptr) {
                local_first[t * n + v] = static_cast<std::uint32_t>(index_map[trees[t]->first(vertex_of[v])]);
            }
        }
    });
    PARMCB_PHASE_END(phase_setup);

    std::vector<std::uint32_t> table(n * n);
    {
        PARMCB_PHASE(phase_gather, PHASE_MPI_BROADCAST);
        std::vector<int> sizes(ranks);
        for (int r = 0; r < ranks; r++) {
            sizes[r] = static_cast<int>((block_begin(r + 1) - block_begin(r)) * n);
        }
        boost::mpi::all_gatherv(world, local_first.data(), table.data(), sizes);
        PARMCB_PHASE_END(phase_gather);
    }
    std::vector<std::uint32_t>().swap(local_first);

    /*
     * The representations of the cycles of the trees of the block, with the representation which is linked to each
     */
    PARMCB_PHASE(phase_candidates, PHASE_SETUP);
    std::vector<std::vector<std::uint64_t>> records(hi - lo);
    for_each_tree<Parallel>(hi - lo, [&](std::size_t t) {
        Tree &tree = *trees[t];
        const std::size_t x = lo + t;
        std::vector<std::uint64_t> &rec = records[t];
        for (std::size_t ei = 0; ei < m; ei++) {
            const Edge &e = edges[ei];
            const std::size_t u = index_map[boost::source(e, g)];
            const std::size_t v = index_map[boost::target(e, g)];
            auto *nu = tree.node(vertex_of[u]).get();
            auto *nv = tree.node(vertex_of[v]).get();
            if (nu == nullptr || nv == nullptr) {
                continue;
            }
            if ((nu->has_pred() && nu->pred() == e) || (nv->has_pred() && nv->pred() == e)) {
                continue; // tree edge
            }
            if (table[x * n + u] == table[x * n + v]) {
                continue; // shortest paths start with the same vertex
            }
            const std::uint64_t key = static_cast<std::uint64_t>(x) * m + ei;
            std::uint64_t partner = NO_KEY;
            if (x == u) {
                partner = static_cast<std::uint64_t>(v) * m + ei;
            } else {
                const std::size_t xprime = table[x * n + u];
                if (table[xprime * n + v] == x) {
                    partner = static_cast<std::uint64_t>(xprime) * m + ei;
                } else if (table[v * n + xprime] == u) {
                    partner = static_cast<std::uint64_t>(v) * m + edge_number.at(tree.node(vertex_of[xprime])->pred());
                }
            }
            rec.push_back(key);
            rec.push_back(partner);
        }
    });
    std::vector<std::uint64_t> local_records;
    for (auto &rec : records) {
        local_records.insert(local_records.end(), rec.begin(), rec.end());
        std::vector<std::uint64_t>().swap(rec);
    }
    std::vector<std::uint32_t>().swap(table);
    PARMCB_PHASE_END(phase_candidates);

    /*
     * The root puts together the representations of a cycle, and chooses the first one of every isometric cycle
     */
    std::vector<std::uint64_t> chosen;
    {
        PARMCB_PHASE(phase_reduce, PHASE_MPI_REDUCE);
        std::vector<std::vector<std::uint64_t>> all_records;
        boost::mpi::gather(world, local_records, all_records, 0);
        PARMCB_PHASE_END(phase_reduce);
        std::vector<std::uint64_t>().swap(local_records);

        if (rank == 0) {
            std::vector<std::uint64_t> keys, partners;
            for (const auto &r : all_records) {
                for (std::size_t i = 0; i + 1 < r.size(); i += 2) {
                    keys.push_back(r[i]);
                    partners.push_back(r[i + 1]);
                }
            }
            std::vector<std::vector<std::uint64_t>>().swap(all_records);

            const std::size_t count = keys.size();
            std::vector<std::size_t> parent(count);
            for (std::size_t i = 0; i < count; i++) {
                parent[i] = i;
            }
            auto find = [&parent](std::size_t x) {
                while (parent[x] != x) {
                    parent[x] = parent[parent[x]];
                    x = parent[x];
                }
                return x;
            };
            std::vector<char> bad(count, 0);
            for (std::size_t i = 0; i < count; i++) {
                std::size_t partner = count;
                if (partners[i] != NO_KEY) {
                    auto it = std::lower_bound(keys.begin(), keys.end(), partners[i]);
                    if (it != keys.end() && *it == partners[i]) {
                        partner = static_cast<std::size_t>(it - keys.begin());
                    }
                }
                if (partner == count) {
                    bad[i] = 1;
                } else {
                    const std::size_t a = find(i), b = find(partner);
                    if (a != b) {
                        parent[a] = b;
                    }
                }
            }
            std::vector<char> bad_component(count, 0);
            for (std::size_t i = 0; i < count; i++) {
                if (bad[i]) {
                    bad_component[find(i)] = 1;
                }
            }
            std::vector<char> in_output(count, 0);
            for (std::size_t i = 0; i < count; i++) {
                const std::size_t root = find(i);
                if (bad_component[root] || in_output[root]) {
                    continue;
                }
                chosen.push_back(keys[i]);
                in_output[root] = 1;
            }
        }
    }
    {
        PARMCB_PHASE(phase_broadcast, PHASE_MPI_BROADCAST);
        boost::mpi::broadcast(world, chosen, 0);
        PARMCB_PHASE_END(phase_broadcast);
    }

    /*
     * The process of the tree of a cycle finds its steps
     */
    PARMCB_PHASE(phase_walks, PHASE_SETUP);
    std::vector<std::uint32_t> local_lengths, local_from, local_to;
    std::vector<WeightType> local_weights;
    for (std::uint64_t key : chosen) {
        const std::size_t x = static_cast<std::size_t>(key / m);
        if (x < lo || x >= hi) {
            continue;
        }
        Tree &tree = *trees[x - lo];
        const Edge &e = edges[static_cast<std::size_t>(key % m)];
        const Vertex a = boost::source(e, g);
        const Vertex b = boost::target(e, g);

        std::vector<std::pair<Vertex, Vertex>> up_a, up_b; // (child, parent)
        for (int side = 0; side < 2; side++) {
            Vertex w = side == 0 ? a : b;
            auto &up = side == 0 ? up_a : up_b;
            auto node = tree.node(w);
            while (node->has_pred()) {
                const Vertex parent = boost::opposite(node->pred(), w, g);
                up.emplace_back(w, parent);
                w = parent;
                node = tree.node(w);
            }
        }
        std::size_t length = 0;
        for (std::size_t i = up_a.size(); i-- > 0;) {
            local_from.push_back(static_cast<std::uint32_t>(index_map[up_a[i].second]));
            local_to.push_back(static_cast<std::uint32_t>(index_map[up_a[i].first]));
            length++;
        }
        local_from.push_back(static_cast<std::uint32_t>(index_map[a]));
        local_to.push_back(static_cast<std::uint32_t>(index_map[b]));
        length++;
        for (const auto &s : up_b) {
            local_from.push_back(static_cast<std::uint32_t>(index_map[s.first]));
            local_to.push_back(static_cast<std::uint32_t>(index_map[s.second]));
            length++;
        }
        local_lengths.push_back(static_cast<std::uint32_t>(length));
        local_weights.push_back(static_cast<WeightType>(
                boost::get(weight_map, e) + tree.node(a)->weight() + tree.node(b)->weight()));
    }
    PARMCB_PHASE_END(phase_walks);

    {
        PARMCB_PHASE(phase_reduce, PHASE_MPI_REDUCE);
        std::vector<std::vector<std::uint32_t>> all_lengths, all_from, all_to;
        std::vector<std::vector<WeightType>> all_weights;
        boost::mpi::gather(world, local_lengths, all_lengths, 0);
        boost::mpi::gather(world, local_from, all_from, 0);
        boost::mpi::gather(world, local_to, all_to, 0);
        boost::mpi::gather(world, local_weights, all_weights, 0);
        PARMCB_PHASE_END(phase_reduce);
        if (rank == 0) {
            for (int r = 0; r < ranks; r++) {
                for (std::size_t j = 0; j < all_lengths[r].size(); j++) {
                    result.offsets.push_back(result.offsets.back() + all_lengths[r][j]);
                    result.weights.push_back(all_weights[r][j]);
                }
                result.from.insert(result.from.end(), all_from[r].begin(), all_from[r].end());
                result.to.insert(result.to.end(), all_to[r].begin(), all_to[r].end());
            }
        }
    }
    return result;
}

} // mpi_detail

} // parmcb

#endif
