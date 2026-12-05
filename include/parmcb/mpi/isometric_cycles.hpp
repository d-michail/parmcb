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
    /// the number of the edge of every step, in the order of the edges of the graph
    std::vector<std::uint32_t> edge;
    std::vector<WeightType> weights;

    std::size_t size() const {
        return weights.size();
    }
};

/**
 * The number of the bits which are set in a word.
 */
inline std::uint32_t popcount64(std::uint64_t x) {
    x = x - ((x >> 1) & 0x5555555555555555ULL);
    x = (x & 0x3333333333333333ULL) + ((x >> 2) & 0x3333333333333333ULL);
    x = (x + (x >> 4)) & 0x0f0f0f0f0f0f0f0fULL;
    return static_cast<std::uint32_t>((x * 0x0101010101010101ULL) >> 56);
}

/**
 * The number of an edge of a graph without multiple edges, found from the numbers of its two vertices. It is a hash
 * table with linear probing, which is much faster than a search in a tree.
 */
class EdgeNumbers {
public:
    static const std::uint32_t NOT_FOUND = static_cast<std::uint32_t>(-1);

    EdgeNumbers(std::size_t vertices, std::size_t edges) : _vertices(vertices) {
        std::size_t capacity = 16;
        while (capacity < 4 * edges) {
            capacity <<= 1;
        }
        _mask = capacity - 1;
        _keys.assign(capacity, static_cast<std::uint64_t>(-1));
        _numbers.assign(capacity, 0);
    }

    void insert(std::size_t u, std::size_t v, std::uint32_t number) {
        put(u, v, number);
        put(v, u, number);
    }

    std::uint32_t find(std::size_t u, std::size_t v) const {
        const std::uint64_t key = static_cast<std::uint64_t>(u) * _vertices + v;
        for (std::size_t slot = hash(key); ; slot = (slot + 1) & _mask) {
            if (_keys[slot] == key) {
                return _numbers[slot];
            }
            if (_keys[slot] == static_cast<std::uint64_t>(-1)) {
                return NOT_FOUND;
            }
        }
    }

private:
    std::size_t hash(std::uint64_t key) const {
        return static_cast<std::size_t>((key * 0x9E3779B97F4A7C15ULL) >> 20) & _mask;
    }

    void put(std::size_t u, std::size_t v, std::uint32_t number) {
        const std::uint64_t key = static_cast<std::uint64_t>(u) * _vertices + v;
        std::size_t slot = hash(key);
        while (_keys[slot] != static_cast<std::uint64_t>(-1)) {
            slot = (slot + 1) & _mask;
        }
        _keys[slot] = key;
        _numbers[slot] = number;
    }

    std::size_t _vertices;
    std::size_t _mask;
    std::vector<std::uint64_t> _keys;
    std::vector<std::uint32_t> _numbers;
};

/**
 * The position of a key in a sorted array of different keys, or a value which is not a position. The keys are
 * numbers below a bound. When the bound is small enough the answer comes from a bit for every number and the number
 * of bits before it, which takes no search, and otherwise from a binary search.
 */
class SortedKeyLookup {
public:
    static const std::size_t NOT_FOUND = static_cast<std::size_t>(-1);

    SortedKeyLookup(const std::vector<std::uint64_t> &keys, std::uint64_t bound) : _keys(keys), _use_bits(false) {
        if (!std::is_sorted(keys.begin(), keys.end()) || std::adjacent_find(keys.begin(), keys.end()) != keys.end()) {
            throw std::logic_error("the keys of the cycles are not sorted");
        }
        // at most 64 MiB of bits, and fewer than 2^32 keys
        if (bound / 8 <= (std::uint64_t(64) << 20) && keys.size() < (std::uint64_t(1) << 32)) {
            _use_bits = true;
            const std::size_t words = static_cast<std::size_t>(bound / 64 + 1);
            _bits.assign(words, 0);
            for (std::uint64_t key : keys) {
                _bits[key >> 6] |= std::uint64_t(1) << (key & 63);
            }
            _before.resize(words);
            std::uint32_t count = 0;
            for (std::size_t w = 0; w < words; w++) {
                _before[w] = count;
                count += popcount64(_bits[w]);
            }
        }
    }

    std::size_t find(std::uint64_t key) const {
        if (_use_bits) {
            const std::size_t word = static_cast<std::size_t>(key >> 6);
            if (word >= _bits.size()) {
                return NOT_FOUND;
            }
            const std::uint64_t mask = std::uint64_t(1) << (key & 63);
            if (!(_bits[word] & mask)) {
                return NOT_FOUND;
            }
            return _before[word] + popcount64(_bits[word] & (mask - 1));
        }
        auto it = std::lower_bound(_keys.begin(), _keys.end(), key);
        return it != _keys.end() && *it == key ? static_cast<std::size_t>(it - _keys.begin()) : NOT_FOUND;
    }

private:
    const std::vector<std::uint64_t> &_keys;
    bool _use_bits;
    std::vector<std::uint64_t> _bits;
    std::vector<std::uint32_t> _before;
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
    EdgeNumbers edge_numbers(n, boost::num_edges(g));
    {
        typename boost::graph_traits<Graph>::edge_iterator ei, eiend;
        for (boost::tie(ei, eiend) = boost::edges(g); ei != eiend; ++ei) {
            edge_numbers.insert(index_map[boost::source(*ei, g)], index_map[boost::target(*ei, g)],
                    static_cast<std::uint32_t>(edges.size()));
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
                    partner = static_cast<std::uint64_t>(v) * m + edge_numbers.find(xprime, index_map[boost::opposite(tree.node(vertex_of[xprime])->pred(), vertex_of[xprime], g)]);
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
            // the position of the partner of every representation, which are independent searches
            SortedKeyLookup lookup(keys, static_cast<std::uint64_t>(n) * m);
            std::vector<std::size_t> partner_of(count, count);
            for_each_tree<Parallel>(count / 4096 + 1, [&](std::size_t chunk) {
                const std::size_t end = std::min(count, (chunk + 1) * 4096);
                for (std::size_t i = chunk * 4096; i < end; i++) {
                    if (partners[i] != NO_KEY) {
                        const std::size_t found = lookup.find(partners[i]);
                        if (found != SortedKeyLookup::NOT_FOUND) {
                            partner_of[i] = found;
                        }
                    }
                }
            });
            std::vector<char> bad(count, 0);
            for (std::size_t i = 0; i < count; i++) {
                const std::size_t partner = partner_of[i];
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
    std::vector<std::uint32_t> local_lengths, local_from, local_to, local_edge;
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

        struct Up {
            Vertex child, parent;
            std::uint32_t edge;
        };
        std::vector<Up> up_a, up_b;
        for (int side = 0; side < 2; side++) {
            Vertex w = side == 0 ? a : b;
            auto &up = side == 0 ? up_a : up_b;
            auto node = tree.node(w);
            while (node->has_pred()) {
                const Vertex parent = boost::opposite(node->pred(), w, g);
                up.push_back(Up { w, parent, edge_numbers.find(index_map[w], index_map[parent]) });
                w = parent;
                node = tree.node(w);
            }
        }
        std::size_t length = 0;
        for (std::size_t i = up_a.size(); i-- > 0;) {
            local_from.push_back(static_cast<std::uint32_t>(index_map[up_a[i].parent]));
            local_to.push_back(static_cast<std::uint32_t>(index_map[up_a[i].child]));
            local_edge.push_back(up_a[i].edge);
            length++;
        }
        local_from.push_back(static_cast<std::uint32_t>(index_map[a]));
        local_to.push_back(static_cast<std::uint32_t>(index_map[b]));
        local_edge.push_back(static_cast<std::uint32_t>(key % m));
        length++;
        for (const auto &s : up_b) {
            local_from.push_back(static_cast<std::uint32_t>(index_map[s.child]));
            local_to.push_back(static_cast<std::uint32_t>(index_map[s.parent]));
            local_edge.push_back(s.edge);
            length++;
        }
        local_lengths.push_back(static_cast<std::uint32_t>(length));
        local_weights.push_back(static_cast<WeightType>(
                boost::get(weight_map, e) + tree.node(a)->weight() + tree.node(b)->weight()));
    }
    PARMCB_PHASE_END(phase_walks);

    {
        PARMCB_PHASE(phase_reduce, PHASE_MPI_REDUCE);
        std::vector<std::vector<std::uint32_t>> all_lengths, all_from, all_to, all_edge;
        std::vector<std::vector<WeightType>> all_weights;
        boost::mpi::gather(world, local_lengths, all_lengths, 0);
        boost::mpi::gather(world, local_from, all_from, 0);
        boost::mpi::gather(world, local_to, all_to, 0);
        boost::mpi::gather(world, local_edge, all_edge, 0);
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
                result.edge.insert(result.edge.end(), all_edge[r].begin(), all_edge[r].end());
            }
        }
    }
    return result;
}

} // mpi_detail

} // parmcb

#endif
