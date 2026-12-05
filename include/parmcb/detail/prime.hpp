#ifndef PARMCB_DETAIL_PRIME_HPP_
#define PARMCB_DETAIL_PRIME_HPP_

//    Copyright (C) Dimitrios Michail 2019 - 2026.
// Distributed under the Boost Software License, Version 1.0.
//    (See accompanying file LICENSE_1_0.txt or copy at
//          https://www.boost.org/LICENSE_1_0.txt)

#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <random>
#include <stdexcept>
#include <type_traits>

#include <boost/multiprecision/cpp_int.hpp>
#include <boost/random/uniform_int_distribution.hpp>

/**
 * @file
 * Prime numbers for the modular arithmetic of the directed minimum cycle basis algorithms.
 */

namespace parmcb {

namespace detail {

/**
 * Signed integer type with 128 bits, used when the primes do not fit in the squares of 64-bit integers.
 *
 * The compilers GCC and Clang have a native type, which is fast. For other compilers, like MSVC, a type of Boost.Multiprecision
 * is used, which is slower but works everywhere. Define PARMCB_NO_NATIVE_INT128 to use it on any compiler.
 */
#if defined(__SIZEOF_INT128__) && !defined(PARMCB_NO_NATIVE_INT128)
typedef __int128 WideInt;
typedef unsigned __int128 WideUInt;
#else
typedef boost::multiprecision::int128_t WideInt;
typedef boost::multiprecision::uint128_t WideUInt;
#endif

/**
 * The largest prime that the algorithms accept. Arithmetic modulo p multiplies two numbers smaller than p, so p^2 must fit
 * in the signed integer type used. The level graph search additionally needs 2p to fit in 64 bits. Together these
 * give p < 2^62 for all integer types with 128 or more bits. The primes are chosen from a range of about 128 d^2 log d,
 * which fits below 2^62 for a cycle space of dimension d up to about 6.7 * 10^7, far beyond any graph which can be
 * processed in practice, as the running time is cubic.
 */
inline std::uint64_t absolute_max_prime() {
    return std::uint64_t(1) << 62;
}

/**
 * The number of bits of the values of a signed integer type, or a large number for arbitrary precision integers.
 * Numeric limits are used when available. The native 128-bit types of the compilers have no numeric limits
 * when compiling in strict standard mode, hence their size is used.
 */
template<class P>
int value_bits() {
    typedef std::numeric_limits<P> Limits;
    if (Limits::is_specialized) {
        return Limits::is_bounded ? static_cast<int>(Limits::digits) : 100000;
    }
    return 8 * static_cast<int>(sizeof(P)) - 1;
}

/**
 * The largest prime p such that p^2 fits in a signed integer type P, and p is below absolute_max_prime(). The
 * type is assumed to be a signed built-in integer or fixed width integer type.
 */
template<class P>
std::uint64_t max_prime() {
    const int bits = value_bits<P>();
    if (bits >= 124) {
        return absolute_max_prime();
    }
    // sqrt(2^bits), rounded down with some slack for the rounding of the floating point computation
    const long double root = std::sqrt(std::ldexp(static_cast<long double>(1), bits));
    const std::uint64_t r = static_cast<std::uint64_t>(root);
    const std::uint64_t m = (r > 4) ? r - 2 : 0;
    return (m < absolute_max_prime()) ? m : absolute_max_prime();
}

/**
 * The number of different values, the random part of a prime is chosen from, that the analysis of the algorithm asks for
 * when the cycle space has dimension d. It is 2^(7 + 2 log d + log log d) in the analysis of the algorithm, 
 * so that the primes are roughly of size 128 d^2 log d.
 */
inline long double desired_prime_range(std::size_t d) {
    const long double logd = std::floor(std::log2(static_cast<long double>(d) + 1));
    const long double loglogd = std::floor(std::log2(logd + 1));
    return std::ldexp(static_cast<long double>(1), static_cast<int>(7 + 2 * logd + loglogd));
}

/**
 * Whether primes of the size asked for by the analysis of the algorithm, fit in the integer type P, so that
 * the error probability promised by the algorithm holds.
 */
template<class P>
bool desired_prime_range_fits(std::size_t d) {
    const long double dd = static_cast<long double>(d) * static_cast<long double>(d);
    return dd + desired_prime_range(d) <= static_cast<long double>(max_prime<P>());
}

inline std::uint64_t mul_mod(std::uint64_t a, std::uint64_t b, std::uint64_t m) {
    return static_cast<std::uint64_t>((static_cast<WideUInt>(a) * static_cast<WideUInt>(b)) % static_cast<WideUInt>(m));
}

inline std::uint64_t pow_mod_u64(std::uint64_t base, std::uint64_t exp, std::uint64_t m) {
    std::uint64_t result = 1 % m;
    base %= m;
    while (exp > 0) {
        if (exp & 1)
            result = mul_mod(result, base, m);
        base = mul_mod(base, base, m);
        exp >>= 1;
    }
    return result;
}

/**
 * Deterministic primality test for 64-bit numbers (Miller-Rabin with the first twelve primes as bases, which is
 * known to be correct for all n < 3.3 * 10^24).
 */
inline bool is_prime_u64(std::uint64_t n) {
    if (n < 2)
        return false;
    static const std::uint64_t bases[] = { 2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37 };
    for (std::uint64_t q : bases) {
        if (n == q)
            return true;
        if (n % q == 0)
            return false;
    }
    std::uint64_t d = n - 1;
    int r = 0;
    while ((d & 1) == 0) {
        d >>= 1;
        r++;
    }
    for (std::uint64_t a : bases) {
        std::uint64_t x = pow_mod_u64(a, d, n);
        if (x == 1 || x == n - 1)
            continue;
        bool composite = true;
        for (int i = 1; i < r; i++) {
            x = mul_mod(x, x, n);
            if (x == n - 1) {
                composite = false;
                break;
            }
        }
        if (composite)
            return false;
    }
    return true;
}

/**
 * Check that primes of the size asked for by the analysis of the algorithm fit in the integer type P, and throw
 * otherwise. The error probability promised by the algorithm is only valid for primes chosen from that range.
 */
template<class P>
void check_prime_range_fits(std::size_t d) {
    if (!desired_prime_range_fits<P>(d)) {
        throw std::invalid_argument("the cycle space is too large for the integer type used for modular arithmetic");
    }
}

/**
 * Pick a random prime p >= d^2, following the choice of the original algorithm: p is d^2 plus a random number
 * of the range asked for by the analysis. Throws if that range does not fit in the integer type P.
 */
template<class P, class Random>
P random_prime(std::size_t d, Random &random) {
    check_prime_range_fits<P>(d);

    const std::uint64_t d2 = static_cast<std::uint64_t>(d) * static_cast<std::uint64_t>(d);
    const std::uint64_t range = static_cast<std::uint64_t>(desired_prime_range(d));

    boost::random::uniform_int_distribution<std::uint64_t> dist(0, range - 1);
    while (true) {
        const std::uint64_t p = d2 + dist(random);
        if (is_prime_u64(p)) {
            return static_cast<P>(p);
        }
    }
}

/**
 * The integer type for the arithmetic modulo a prime of the type P, and the conversion of the prime to it. The
 * arithmetic (the inverse with the extended Euclidean algorithm, and the normalization of the values) needs a signed
 * type: with an unsigned one every prime looks unlucky, and the results are wrong. A prime of an unsigned type is
 * therefore used with the signed type of the same size, which is the same as long as it fits in it, and it is
 * rejected when it does not. Other types stay the same.
 */
template<class P, bool unsigned_integer = std::is_integral<P>::value && std::is_unsigned<P>::value
        && !std::is_same<P, bool>::value>
struct ArithmeticPrime {
    typedef P type;

    static const P& convert(const P &p) {
        return p;
    }
};

template<class P>
struct ArithmeticPrime<P, true> {
    typedef typename std::make_signed<P>::type type;

    static type convert(const P &p) {
        if (p > static_cast<P>((std::numeric_limits<type>::max)())) {
            throw std::invalid_argument("p is too large, its square must fit in the integer type used for modular arithmetic");
        }
        return static_cast<type>(p);
    }
};

/**
 * Check a prime number provided by the user. A number which is not prime makes the algorithm silently compute wrong
 * results, as the arithmetic modulo p is not a field. For integer types with up to 128 bits the check is
 * complete: p must be prime, and p^2 must fit in the type. Larger types, like arbitrary precision integers, are only
 * checked to be at least 2, as the check of primality is not available for them.
 */
template<class P>
void validate_prime(const P &p) {
    if (p < 2) {
        throw std::invalid_argument("p must be a prime number");
    }
    if (value_bits<P>() <= 128) {
        // compare in the type of the prime, before converting to 64 bits
        if (p > static_cast<P>(max_prime<P>())) {
            throw std::invalid_argument("p is too large, its square must fit in the integer type used for modular arithmetic");
        }
        if (!is_prime_u64(static_cast<std::uint64_t>(p))) {
            throw std::invalid_argument("p is not a prime number");
        }
    }
}

} // detail

} // parmcb

#endif
