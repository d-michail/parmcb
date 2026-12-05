#ifndef PARMCB_DETAIL_COMBINATION_TREE_FP_HPP_
#define PARMCB_DETAIL_COMBINATION_TREE_FP_HPP_

//    Copyright (C) Dimitrios Michail 2019 - 2026.
// Distributed under the Boost Software License, Version 1.0.
//    (See accompanying file LICENSE_1_0.txt or copy at
//          https://www.boost.org/LICENSE_1_0.txt)

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <random>
#include <utility>
#include <vector>

namespace parmcb {

namespace detail {

/**
 * The binary tree of CombinationTree for cycles with coefficients in GF(p), for directed graphs. A cycle is a
 * sorted list of (coordinate, coefficient) with the coefficient being plus or minus one, and the random linear
 * combinations have coefficients chosen uniformly from GF(p). A combination of cycles is orthogonal to a vector
 * if the cycles are, and otherwise it is orthogonal with probability at most 1/p, see Lemma 3.1 of Amaldi,
 * Iuliano, Jurkiewicz, Mehlhorn and Rizzi. The prime must be smaller than 2^31.
 */
class CombinationTreeFp {
public:
    typedef std::vector<std::pair<std::uint32_t, int>> Cycle;
    static const std::size_t NOT_FOUND = static_cast<std::size_t>(-1);

    CombinationTreeFp(const std::vector<Cycle> &cycles, std::size_t dimension, std::uint32_t p, std::size_t k,
            std::size_t block_size, std::uint64_t seed) :
            _cycles(cycles), _dimension(dimension), _p(p), _modulus(2 * static_cast<std::uint64_t>(p) * p), _k(k), _block(
                    std::max<std::size_t>(1, block_size)), _random(seed) {
        _blocks = (cycles.size() + _block - 1) / _block;
        if (_blocks > 0) {
            std::vector<std::uint32_t> unused;
            build(0, _blocks, false, false, unused);
        }
    }

    std::size_t stored_words() const {
        return _pool.size();
    }

    /**
     * The first cycle which has a non-zero product with a vector, given as dimension numbers in [0,p), or NOT_FOUND.
     * The number of decisions taken is added to decisions.
     */
    std::size_t find(const std::vector<std::uint32_t> &s, std::size_t &decisions) const {
        if (_blocks == 0) {
            return NOT_FOUND;
        }
        std::size_t id = 0;
        while (_nodes[id].right != NO_NODE) {
            const Node &n = _nodes[id];
            const Node &left = _nodes[n.left];
            bool go_left = false;
            if (left.hi - left.lo == 1) {
                go_left = block_first(left.lo, s) != NOT_FOUND;
            } else {
                for (std::size_t t = 0; t < _k && !go_left; t++) {
                    go_left = dense_product(&_pool[left.combo + t * _dimension], s) != 0;
                }
            }
            decisions++;
            id = go_left ? n.left : n.right;
        }
        return block_first(_nodes[id].lo, s);
    }

    std::size_t find_linear(const std::vector<std::uint32_t> &s) const {
        for (std::size_t j = 0; j < _cycles.size(); j++) {
            if (product(j, s) != 0) {
                return j;
            }
        }
        return NOT_FOUND;
    }

    /**
     * Product of a cycle and a vector, modulo p.
     */
    std::uint32_t product(std::size_t j, const std::vector<std::uint32_t> &s) const {
        std::int64_t acc = 0;
        for (const auto &entry : _cycles[j]) {
            acc += entry.second > 0 ? static_cast<std::int64_t>(s[entry.first]) : -static_cast<std::int64_t>(s[entry.first]);
        }
        acc %= static_cast<std::int64_t>(_p);
        if (acc < 0) {
            acc += _p;
        }
        return static_cast<std::uint32_t>(acc);
    }

private:
    static const std::size_t NO_NODE = static_cast<std::size_t>(-1);

    struct Node {
        std::size_t lo, hi;
        std::size_t left, right;
        std::size_t combo;
    };

    /**
     * Product of two dense vectors modulo p, with a few reductions: the accumulator is kept below twice the square
     * of p, which is a multiple of p, and a product is below the square of p.
     */
    std::uint32_t dense_product(const std::uint32_t *a, const std::vector<std::uint32_t> &b) const {
        std::uint64_t acc = 0;
        for (std::size_t i = 0; i < _dimension; i++) {
            acc += static_cast<std::uint64_t>(a[i]) * b[i];
            if (acc >= _modulus) {
                acc -= _modulus;
            }
        }
        return static_cast<std::uint32_t>(acc % _p);
    }

    std::size_t block_first(std::size_t block, const std::vector<std::uint32_t> &s) const {
        const std::size_t begin = block * _block;
        const std::size_t end = std::min(_cycles.size(), begin + _block);
        for (std::size_t j = begin; j < end; j++) {
            if (product(j, s) != 0) {
                return j;
            }
        }
        return NOT_FOUND;
    }

    std::size_t build(std::size_t lo, std::size_t hi, bool is_left, bool need, std::vector<std::uint32_t> &out) {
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
        std::vector<std::uint32_t> a, b;
        const std::size_t l = build(lo, mid, true, compute, a);
        const std::size_t r = build(mid, hi, false, compute, b);
        _nodes[id].left = l;
        _nodes[id].right = r;

        if (compute) {
            out.resize(a.size());
            for (std::size_t i = 0; i < a.size(); i++) {
                std::uint32_t v = a[i] + b[i];
                out[i] = v >= _p ? v - _p : v;
            }
            if (is_left) {
                _nodes[id].combo = _pool.size();
                _pool.insert(_pool.end(), out.begin(), out.end());
            }
        }
        return id;
    }

    void leaf_combinations(std::size_t block, std::vector<std::uint32_t> &out) {
        out.assign(_k * _dimension, 0);
        const std::size_t begin = block * _block;
        const std::size_t end = std::min(_cycles.size(), begin + _block);
        std::uniform_int_distribution<std::uint32_t> lambda(0, _p - 1);
        for (std::size_t j = begin; j < end; j++) {
            for (std::size_t t = 0; t < _k; t++) {
                const std::uint32_t l = lambda(_random);
                const std::uint32_t minus_l = l == 0 ? 0 : _p - l;
                std::uint32_t *d = &out[t * _dimension];
                for (const auto &entry : _cycles[j]) {
                    std::uint32_t v = d[entry.first] + (entry.second > 0 ? l : minus_l);
                    d[entry.first] = v >= _p ? v - _p : v;
                }
            }
        }
    }

    const std::vector<Cycle> &_cycles;
    std::size_t _dimension;
    std::uint32_t _p;
    std::uint64_t _modulus;
    std::size_t _k;
    std::size_t _block;
    std::size_t _blocks;
    std::mt19937_64 _random;
    std::vector<Node> _nodes;
    std::vector<std::uint32_t> _pool;
};

} // detail

} // parmcb

#endif
