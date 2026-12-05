#ifndef PARMCB_DETAIL_COMBINATION_TREE_HPP_
#define PARMCB_DETAIL_COMBINATION_TREE_HPP_

//    Copyright (C) Dimitrios Michail 2019 - 2026.
// Distributed under the Boost Software License, Version 1.0.
//    (See accompanying file LICENSE_1_0.txt or copy at
//          https://www.boost.org/LICENSE_1_0.txt)

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <random>
#include <vector>

namespace parmcb {

namespace detail {

/**
 * Parity of the number of one bits in a word, without compiler specific functions.
 */
inline unsigned parity64(std::uint64_t x) {
    x ^= x >> 32;
    x ^= x >> 16;
    x ^= x >> 8;
    x ^= x >> 4;
    x ^= x >> 2;
    x ^= x >> 1;
    return static_cast<unsigned>(x & 1);
}

/**
 * A binary tree on top of a list of cycles over GF(2), which finds the first cycle of the list having an odd
 * intersection with a given vector (Amaldi, Iuliano, Jurkiewicz, Mehlhorn, Rizzi, Section 3).
 *
 * The cycles are grouped into blocks of consecutive cycles and a balanced binary tree is built over the blocks. In
 * the left child of every node, the tree keeps k random linear combinations of the cycles under it. A search
 * starts at the root and goes left if one of the k combinations of the left child has an odd intersection with the
 * vector, and right otherwise. If the left child is a single block, its cycles are tested one by one, which is
 * exact. A combination of cycles which are all orthogonal to the vector is orthogonal, so the search never goes
 * right when it should not. It goes right when it should go left with probability at most 2^-k per decision.
 * The final block is always scanned exactly, therefore a wrong decision to the right in the last step of a
 * search can be detected, whereas a wrong decision which leads to a later cycle can not.
 *
 * The cycles are given as sorted lists of coordinates in [0, dimension).
 */
class CombinationTree {
public:
    static const std::size_t NOT_FOUND = static_cast<std::size_t>(-1);

    CombinationTree(const std::vector<std::vector<std::uint32_t>> &cycles, std::size_t dimension, std::size_t k,
            std::size_t block_size, std::uint64_t seed) :
            _cycles(cycles), _dimension(dimension), _words((dimension + 63) / 64), _k(k), _block(
                    std::max<std::size_t>(1, block_size)), _random(seed) {
        _blocks = (cycles.size() + _block - 1) / _block;
        if (_blocks > 0) {
            std::vector<std::uint64_t> unused;
            build(0, _blocks, false, false, unused);
        }
    }

    std::size_t words() const {
        return _words;
    }

    std::size_t k() const {
        return _k;
    }

    /**
     * Number of random combinations which are stored.
     */
    std::size_t stored_words() const {
        return _pool.size();
    }

    /**
     * The first cycle which has an odd intersection with a vector given as a dense bitset of words() words, or
     * NOT_FOUND. The number of decisions taken is added to decisions.
     */
    std::size_t find(const std::vector<std::uint64_t> &s, std::size_t &decisions) const {
        if (_blocks == 0) {
            return NOT_FOUND;
        }
        std::size_t id = 0;
        while (_nodes[id].right != NO_NODE) {
            const Node &n = _nodes[id];
            const Node &left = _nodes[n.left];
            bool go_left = false;
            if (left.hi - left.lo == 1) {
                go_left = block_has_odd(left.lo, s) != NOT_FOUND;
            } else {
                for (std::size_t t = 0; t < _k && !go_left; t++) {
                    const std::uint64_t *d = &_pool[left.combo + t * _words];
                    std::uint64_t acc = 0;
                    for (std::size_t w = 0; w < _words; w++) {
                        acc ^= d[w] & s[w];
                    }
                    go_left = parity64(acc) != 0;
                }
            }
            decisions++;
            id = go_left ? n.left : n.right;
        }
        return block_has_odd(_nodes[id].lo, s);
    }

    /**
     * The first cycle which has an odd intersection with a vector, by scanning all of the cycles.
     */
    std::size_t find_linear(const std::vector<std::uint64_t> &s) const {
        for (std::size_t j = 0; j < _cycles.size(); j++) {
            if (is_odd(j, s)) {
                return j;
            }
        }
        return NOT_FOUND;
    }

    bool is_odd(std::size_t j, const std::vector<std::uint64_t> &s) const {
        unsigned parity = 0;
        for (std::uint32_t c : _cycles[j]) {
            parity ^= static_cast<unsigned>((s[c >> 6] >> (c & 63)) & 1);
        }
        return parity != 0;
    }

private:
    static const std::size_t NO_NODE = static_cast<std::size_t>(-1);

    struct Node {
        std::size_t lo, hi;  // range of blocks
        std::size_t left, right;
        std::size_t combo;   // offset of the combinations in the pool
    };

    /**
     * The first cycle of a block which has an odd intersection with the vector, or NOT_FOUND.
     */
    std::size_t block_has_odd(std::size_t block, const std::vector<std::uint64_t> &s) const {
        const std::size_t begin = block * _block;
        const std::size_t end = std::min(_cycles.size(), begin + _block);
        for (std::size_t j = begin; j < end; j++) {
            if (is_odd(j, s)) {
                return j;
            }
        }
        return NOT_FOUND;
    }

    /**
     * Build the subtree over the blocks [lo, hi). The combinations of a node are computed if its parent needs them
     * to compute its own, or if it is a left child with more than one block, and in the second case they are stored.
     */
    std::size_t build(std::size_t lo, std::size_t hi, bool is_left, bool need, std::vector<std::uint64_t> &out) {
        const std::size_t id = _nodes.size();
        _nodes.push_back(Node { lo, hi, NO_NODE, NO_NODE, 0 });
        const std::size_t count = hi - lo;
        const bool compute = need || (is_left && count > 1);

        if (count == 1) {
            if (compute) {
                leaf_combinations(lo, out);
            }
            return id;
        }

        const std::size_t mid = lo + count / 2;
        std::vector<std::uint64_t> a, b;
        const std::size_t l = build(lo, mid, true, compute, a);
        const std::size_t r = build(mid, hi, false, compute, b);
        _nodes[id].left = l;
        _nodes[id].right = r;

        if (compute) {
            out.resize(a.size());
            for (std::size_t i = 0; i < a.size(); i++) {
                out[i] = a[i] ^ b[i];
            }
            if (is_left) {
                _nodes[id].combo = _pool.size();
                _pool.insert(_pool.end(), out.begin(), out.end());
            }
        }
        return id;
    }

    /**
     * k random combinations of the cycles of a block, as k bitsets of words() words.
     */
    void leaf_combinations(std::size_t block, std::vector<std::uint64_t> &out) {
        out.assign(_k * _words, 0);
        const std::size_t begin = block * _block;
        const std::size_t end = std::min(_cycles.size(), begin + _block);
        const std::size_t lambda_words = (_k + 63) / 64;
        std::vector<std::uint64_t> lambda(lambda_words);
        for (std::size_t j = begin; j < end; j++) {
            for (auto &w : lambda) {
                w = _random();
            }
            for (std::size_t t = 0; t < _k; t++) {
                if ((lambda[t >> 6] >> (t & 63)) & 1) {
                    std::uint64_t *d = &out[t * _words];
                    for (std::uint32_t c : _cycles[j]) {
                        d[c >> 6] ^= std::uint64_t(1) << (c & 63);
                    }
                }
            }
        }
    }

    const std::vector<std::vector<std::uint32_t>> &_cycles;
    std::size_t _dimension;
    std::size_t _words;
    std::size_t _k;
    std::size_t _block;
    std::size_t _blocks;
    std::mt19937_64 _random;
    std::vector<Node> _nodes;
    std::vector<std::uint64_t> _pool;
};

} // detail

} // parmcb

#endif
