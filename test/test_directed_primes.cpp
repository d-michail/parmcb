//    Copyright (C) Dimitrios Michail 2019 - 2026.
// Distributed under the Boost Software License, Version 1.0.
//    (See accompanying file LICENSE_1_0.txt or copy at
//          https://www.boost.org/LICENSE_1_0.txt)

#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"

#include <cstdint>
#include <list>
#include <random>
#include <vector>

#include <boost/graph/adjacency_list.hpp>
#include <boost/multiprecision/cpp_int.hpp>
#include <boost/multiprecision/miller_rabin.hpp>
#include <boost/property_map/property_map.hpp>

#include <parmcb/parmcb_approx_sva_directed.hpp>
#include <parmcb/parmcb_dir_sva_signed.hpp>
#include <parmcb/parmcb_sva_directed.hpp>
#include <parmcb/verify.hpp>

#include "directed_oracle.hpp"

using namespace boost;
using parmcb::detail::WideInt;
using parmcb::detail::WideUInt;
typedef boost::multiprecision::int128_t BoostInt128;
typedef adjacency_list<vecS, vecS, directedS, no_property, property<edge_weight_t, double> > DiGraph;
typedef graph_traits<DiGraph>::edge_descriptor DiEdge;
typedef std::list<std::pair<DiEdge, int>> DiCycle;

static bool trial_division(std::uint64_t n) {
    if (n < 2)
        return false;
    for (std::uint64_t t = 2; t * t <= n; t++)
        if (n % t == 0)
            return false;
    return true;
}

TEST_CASE("primality test agrees with trial division") {
    for (std::uint64_t n = 0; n < 200000; n++) {
        if (parmcb::detail::is_prime_u64(n) != trial_division(n)) {
            FAIL("disagreement at " << n);
        }
    }
}

TEST_CASE("primality test on large numbers") {
    using parmcb::detail::is_prime_u64;
    // Carmichael numbers and strong pseudoprimes to many bases
    for (std::uint64_t c : { 561ULL, 1105ULL, 1729ULL, 2821ULL, 6601ULL, 3215031751ULL, 2152302898747ULL, 3474749660383ULL,
            341550071728321ULL, 3825123056546413051ULL }) {
        CHECK_MESSAGE(!is_prime_u64(c), "composite " << c);
    }
    for (std::uint64_t q : { 1000000007ULL, 2147483647ULL, 4294967291ULL, (1ULL << 61) - 1, 4611686018427387847ULL,
            9223372036854775783ULL, 18446744073709551557ULL }) {
        CHECK_MESSAGE(is_prime_u64(q), "prime " << q);
    }
    // products of two large primes
    CHECK(!is_prime_u64(4294967291ULL * 3ULL));
    CHECK(!is_prime_u64(2147483647ULL * 2147483629ULL));
}

TEST_CASE("largest usable prime for each integer type") {
    using namespace parmcb::detail;
    CHECK(max_prime<std::int32_t>() < 46341);
    CHECK(max_prime<std::int32_t>() > 46000);
    // p^2 must fit in a signed 64 bit integer
    const std::uint64_t m64 = max_prime<std::int64_t>();
    CHECK(static_cast<WideUInt>(m64) * m64 <= static_cast<WideUInt>(std::numeric_limits<std::int64_t>::max()));
    CHECK(m64 > 3000000000ULL);
    CHECK(max_prime<WideInt>() == absolute_max_prime());
    CHECK(max_prime<BoostInt128>() == absolute_max_prime());
    CHECK(absolute_max_prime() == (1ULL << 62));
}

TEST_CASE("the prime range asked for by the analysis fits as far as expected, and there is no silent clamping") {
    using namespace parmcb::detail;
    CHECK(desired_prime_range_fits<std::int64_t>(500));
    CHECK(desired_prime_range_fits<std::int64_t>(2000));
    // the range of the analysis does not fit in 64 bit arithmetic for larger cycle spaces
    CHECK(!desired_prime_range_fits<std::int64_t>(3000));
    CHECK(!desired_prime_range_fits<std::int64_t>(50000));
    // but it does in 128 bit arithmetic, for any feasible graph
    CHECK(desired_prime_range_fits<WideInt>(3000));
    CHECK(desired_prime_range_fits<WideInt>(1000000));
    CHECK(desired_prime_range_fits<BoostInt128>(1000000));
    CHECK(!desired_prime_range_fits<WideInt>(std::size_t(100000000ULL)));
    CHECK(!desired_prime_range_fits<WideInt>(std::size_t(10000000000ULL)));

    std::mt19937_64 rng(1);
    CHECK_THROWS_AS(random_prime<std::int64_t>(3000, rng), std::invalid_argument);
    CHECK_THROWS_AS(random_prime<std::int64_t>(100000, rng), std::invalid_argument);
    CHECK_THROWS_AS(random_prime<WideInt>(std::size_t(10000000000ULL), rng), std::invalid_argument);
}

TEST_CASE("random primes are prime, of the right size, and independent of the integer type") {
    using namespace parmcb::detail;
    for (std::size_t d : { std::size_t(1), std::size_t(2), std::size_t(10), std::size_t(500), std::size_t(2000) }) {
        std::mt19937_64 r1(d), r2(d), r3(d);
        for (int i = 0; i < 20; i++) {
            const std::int64_t p = random_prime<std::int64_t>(d, r1);
            CHECK(is_prime_u64(static_cast<std::uint64_t>(p)));
            CHECK(static_cast<std::uint64_t>(p) >= d * d);
            CHECK(static_cast<std::uint64_t>(p) < d * d + static_cast<std::uint64_t>(desired_prime_range(d)));
            // the same random number generator gives the same prime in every integer type
            CHECK(static_cast<std::uint64_t>(random_prime<WideInt>(d, r2)) == static_cast<std::uint64_t>(p));
            CHECK(static_cast<std::uint64_t>(random_prime<BoostInt128>(d, r3)) == static_cast<std::uint64_t>(p));
        }
    }
    // large cycle spaces, which need 128 bit integers
    for (std::size_t d : { std::size_t(3000), std::size_t(60000), std::size_t(1000000), std::size_t(50000000) }) {
        std::mt19937_64 rng(d);
        for (int i = 0; i < 5; i++) {
            const std::uint64_t p = static_cast<std::uint64_t>(random_prime<WideInt>(d, rng));
            CHECK(is_prime_u64(p));
            CHECK(p >= static_cast<std::uint64_t>(d) * d);
            CHECK(p <= max_prime<WideInt>());
        }
    }
}

TEST_CASE("a prime provided by the user is validated") {
    using parmcb::detail::validate_prime;
    CHECK_NOTHROW(validate_prime(std::int64_t(1000000007)));
    CHECK_NOTHROW(validate_prime(std::int64_t(2)));
    CHECK_NOTHROW(validate_prime(WideInt(4611686018427387847ULL)));
    CHECK_NOTHROW(validate_prime(boost::multiprecision::cpp_int(41)));

    CHECK_THROWS_AS(validate_prime(std::int64_t(0)), std::invalid_argument);
    CHECK_THROWS_AS(validate_prime(std::int64_t(1)), std::invalid_argument);
    CHECK_THROWS_AS(validate_prime(std::int64_t(-7)), std::invalid_argument);
    CHECK_THROWS_AS(validate_prime(std::int64_t(1000000008)), std::invalid_argument);       // composite
    CHECK_THROWS_AS(validate_prime(std::int64_t(3215031751LL)), std::invalid_argument);     // strong pseudoprime
    // prime, but its square does not fit in a 64 bit integer
    CHECK_THROWS_AS(validate_prime(std::int64_t(4294967291LL)), std::invalid_argument);
    CHECK_THROWS_AS(validate_prime(boost::multiprecision::cpp_int(1)), std::invalid_argument);
}

template<class Int>
static void check_validation_of_128_bit_type() {
    using parmcb::detail::validate_prime;
    CHECK_NOTHROW(validate_prime(Int(2)));
    CHECK_NOTHROW(validate_prime(Int(1000000007)));
    CHECK_NOTHROW(validate_prime(Int(4611686018427387847ULL)));       // the largest prime below 2^62
    CHECK_THROWS_AS(validate_prime(Int(1)), std::invalid_argument);
    CHECK_THROWS_AS(validate_prime(Int(-3)), std::invalid_argument);
    CHECK_THROWS_AS(validate_prime(Int(15)), std::invalid_argument);                 // composite
    CHECK_THROWS_AS(validate_prime(Int(1000000008)), std::invalid_argument);
    CHECK_THROWS_AS(validate_prime(Int(3215031751ULL)), std::invalid_argument);      // strong pseudoprime
    // prime numbers, but larger than the algorithms accept
    CHECK_THROWS_AS(validate_prime(Int(9223372036854775783ULL)), std::invalid_argument);   // largest prime below 2^63
    // larger than 64 bits. Converting it to 64 bits would give 7, which is a small prime
    CHECK_THROWS_AS(validate_prime((Int(1) << 64) + Int(7)), std::invalid_argument);
    CHECK_THROWS_AS(validate_prime(Int(1) << 100), std::invalid_argument);
}

TEST_CASE("a prime provided by the user is validated, native 128 bit integers") {
    check_validation_of_128_bit_type<WideInt>();
}

TEST_CASE("a prime provided by the user is validated, boost 128 bit integers") {
    // the type needs more than 16 bytes in memory, which must not make the validation skip the checks
    check_validation_of_128_bit_type<BoostInt128>();
}

TEST_CASE("the algorithms reject invalid primes of every integer type") {
    DiGraph g(3);
    add_edge(0, 1, 1.0, g);
    add_edge(1, 2, 1.0, g);
    add_edge(2, 0, 1.0, g);
    auto weight = get(edge_weight, g);
    std::vector<DiCycle> cycles;

    CHECK_THROWS_AS(parmcb::mcb_sva_directed_fixed_prime(g, weight, std::back_inserter(cycles), BoostInt128(15)), std::invalid_argument);
    CHECK_THROWS_AS(parmcb::mcb_sva_directed_fixed_prime(g, weight, std::back_inserter(cycles), WideInt(15)), std::invalid_argument);
    CHECK_THROWS_AS(parmcb::mcb_dir_sva_signed(g, weight, BoostInt128(15), std::back_inserter(cycles)), std::invalid_argument);
    CHECK_THROWS_AS(parmcb::mcb_dir_sva_signed(g, weight, (WideInt(1) << 64) + WideInt(7), std::back_inserter(cycles)), std::invalid_argument);
    CHECK_THROWS_AS(parmcb::mcb_sva_directed_fixed_prime(g, weight, std::back_inserter(cycles), (BoostInt128(1) << 64) + BoostInt128(7)), std::invalid_argument);
    CHECK(cycles.empty());
    CHECK_NOTHROW(parmcb::mcb_sva_directed_fixed_prime(g, weight, std::back_inserter(cycles), BoostInt128(7)));
    CHECK(cycles.size() == 1);
}

TEST_CASE("value bits of the integer types") {
    using parmcb::detail::value_bits;
    CHECK(value_bits<std::int32_t>() == 31);
    CHECK(value_bits<std::int64_t>() == 63);
    // 127 for the native type, and Boost reports 128 for its type: both are between 124 and 128 bits
    CHECK(value_bits<WideInt>() >= 127);
    CHECK(value_bits<WideInt>() <= 128);
    CHECK(value_bits<BoostInt128>() >= 127);
    CHECK(value_bits<BoostInt128>() <= 128);
    CHECK(value_bits<boost::multiprecision::cpp_int>() > 128);
}

/* the largest prime which is at most the bound */
static std::uint64_t prime_at_most(std::uint64_t bound) {
    while (!trial_division(bound))
        bound--;
    return bound;
}

TEST_CASE("a prime of an unsigned type gives the same cycles as the prime of the signed type of the same size") {
    // an unsigned prime used to make every prime look unlucky, as the arithmetic needs a signed type
    std::mt19937 rng(91);
    // the largest primes whose square fits in 32 and in 64 bits with a sign
    const std::uint32_t prime32 = static_cast<std::uint32_t>(prime_at_most(46340));
    const std::uint64_t prime64 = prime_at_most(3037000499ULL);
    for (int iteration = 0; iteration < 25; iteration++) {
        const std::size_t n = 4 + rng() % 8;
        auto edges = oracle::random_edges(rng, n, n + 3 + rng() % 8, false, 4);
        DiGraph g(n);
        for (const auto &e : edges)
            add_edge(e.s, e.t, e.w, g);
        auto weight = get(edge_weight, g);

        std::vector<DiCycle> expected, a, b, c, d, e, f, h, expected_paths, expected_paths_tbb;
        const double w = parmcb::mcb_sva_directed_fixed_prime(g, weight, std::back_inserter(expected), std::int64_t(1000000007));
        // the first and second paths algorithm finds other cycles of the same weight
        CHECK(parmcb::mcb_dir_sva_signed(g, weight, std::int64_t(1000000007), std::back_inserter(expected_paths)) == w);
        CHECK(parmcb::mcb_dir_sva_signed_tbb(g, weight, std::int64_t(40009), std::back_inserter(expected_paths_tbb)) == w);
        CHECK(parmcb::mcb_sva_directed_fixed_prime(g, weight, std::back_inserter(a), std::uint64_t(1000000007)) == w);
        CHECK(parmcb::mcb_sva_directed_fixed_prime(g, weight, std::back_inserter(b), std::uint32_t(40009)) == w);
        CHECK(parmcb::mcb_sva_directed_fixed_prime(g, weight, std::back_inserter(c), prime64) == w);
        CHECK(parmcb::mcb_sva_directed_fixed_prime(g, weight, std::back_inserter(d), prime32) == w);
        CHECK(parmcb::mcb_dir_sva_signed(g, weight, std::uint64_t(1000000007), std::back_inserter(e)) == w);
        CHECK(parmcb::mcb_sva_directed_fixed_prime_tbb(g, weight, std::back_inserter(f), std::uint64_t(1000000007)) == w);
        CHECK(parmcb::mcb_dir_sva_signed_tbb(g, weight, std::uint32_t(40009), std::back_inserter(h)) == w);
        // the cycles are the same ones, not only the weight
        CHECK(a == expected);
        CHECK(b == expected);
        CHECK(c == expected);
        CHECK(d == expected);
        CHECK(e == expected_paths);
        CHECK(f == expected);
        CHECK(h == expected_paths_tbb);
        CHECK(parmcb::is_directed_cycle_basis(g, a));

        // the randomized algorithm with an unsigned type for the arithmetic gives the same result as with the signed one
        std::vector<DiCycle> signed_run, unsigned_run, unsigned_run32;
        const double ws = parmcb::mcb_sva_directed<DiGraph, decltype(weight), std::back_insert_iterator<std::vector<DiCycle>>,
                std::int64_t>(g, weight, std::back_inserter(signed_run), 1e-6, 5);
        const double wu = parmcb::mcb_sva_directed<DiGraph, decltype(weight), std::back_insert_iterator<std::vector<DiCycle>>,
                std::uint64_t>(g, weight, std::back_inserter(unsigned_run), 1e-6, 5);
        const double wu32 = parmcb::mcb_sva_directed<DiGraph, decltype(weight), std::back_insert_iterator<std::vector<DiCycle>>,
                std::uint32_t>(g, weight, std::back_inserter(unsigned_run32), 1e-6, 5);
        CHECK(ws == wu);
        CHECK(ws == wu32);
        CHECK(signed_run == unsigned_run);
        CHECK(signed_run == unsigned_run32);

        // and the approximation with a prime
        std::vector<DiCycle> approx_signed, approx_unsigned;
        const double as = parmcb::approx_mcb_sva_directed_fixed_prime(g, weight, 2, std::back_inserter(approx_signed), std::int64_t(1000000007));
        const double au = parmcb::approx_mcb_sva_directed_fixed_prime(g, weight, 2, std::back_inserter(approx_unsigned), std::uint64_t(1000000007));
        CHECK(as == au);
        CHECK(approx_signed == approx_unsigned);
    }
}

TEST_CASE("a prime of an unsigned type is validated as the one of the signed type of the same size") {
    DiGraph g(3);
    add_edge(0, 1, 1.0, g);
    add_edge(1, 2, 1.0, g);
    add_edge(2, 0, 1.0, g);
    std::vector<DiCycle> cycles;
    auto weight = get(edge_weight, g);
    // not a prime
    CHECK_THROWS_AS(parmcb::mcb_sva_directed_fixed_prime(g, weight, std::back_inserter(cycles), std::uint64_t(15)), std::invalid_argument);
    CHECK_THROWS_AS(parmcb::mcb_sva_directed_fixed_prime(g, weight, std::back_inserter(cycles), std::uint32_t(1)), std::invalid_argument);
    // a prime whose square does not fit in the signed type, which the unsigned type of the same size could hold
    CHECK_THROWS_AS(parmcb::mcb_sva_directed_fixed_prime(g, weight, std::back_inserter(cycles), std::uint64_t(4294967291ULL)), std::invalid_argument);
    CHECK_THROWS_AS(parmcb::mcb_sva_directed_fixed_prime(g, weight, std::back_inserter(cycles), std::uint32_t(65521)), std::invalid_argument);
    CHECK_THROWS_AS(parmcb::mcb_sva_directed_fixed_prime(g, weight, std::back_inserter(cycles), std::uint64_t(18446744073709551557ULL)), std::invalid_argument);
    // and the message tells that the prime is too large, also when it does not fit in the signed type at all
    CHECK_THROWS_WITH_AS(parmcb::mcb_sva_directed_fixed_prime(g, weight, std::back_inserter(cycles), std::uint64_t(18446744073709551557ULL)),
            "p is too large, its square must fit in the integer type used for modular arithmetic", std::invalid_argument);
    CHECK_THROWS_WITH_AS(parmcb::mcb_sva_directed_fixed_prime(g, weight, std::back_inserter(cycles), std::uint32_t(4294967291U)),
            "p is too large, its square must fit in the integer type used for modular arithmetic", std::invalid_argument);
    CHECK_THROWS_AS(parmcb::mcb_dir_sva_signed(g, weight, std::uint64_t(4294967291ULL), std::back_inserter(cycles)), std::invalid_argument);
    CHECK_THROWS_AS(parmcb::approx_mcb_sva_directed_fixed_prime(g, weight, 2, std::back_inserter(cycles), std::uint64_t(4294967291ULL)), std::invalid_argument);
    CHECK(cycles.empty());
    CHECK_NOTHROW(parmcb::mcb_sva_directed_fixed_prime(g, weight, std::back_inserter(cycles), std::uint8_t(7)));
    CHECK(cycles.size() == 1);
}

TEST_CASE("the algorithms reject a prime which is not valid") {
    DiGraph g(3);
    add_edge(0, 1, 1.0, g);
    add_edge(1, 2, 1.0, g);
    add_edge(2, 0, 1.0, g);
    std::vector<DiCycle> cycles;
    auto weight = get(edge_weight, g);
    CHECK_THROWS_AS(parmcb::mcb_sva_directed_fixed_prime(g, weight, std::back_inserter(cycles), std::int64_t(15)), std::invalid_argument);
    CHECK_THROWS_AS(parmcb::mcb_dir_sva_signed(g, weight, std::int64_t(15), std::back_inserter(cycles)), std::invalid_argument);
    CHECK_THROWS_AS(parmcb::mcb_sva_directed_fixed_prime(g, weight, std::back_inserter(cycles), std::int64_t(4294967291LL)), std::invalid_argument);
    CHECK(cycles.empty());
    CHECK_NOTHROW(parmcb::mcb_sva_directed_fixed_prime(g, weight, std::back_inserter(cycles), std::int64_t(7)));
    CHECK(cycles.size() == 1);
}

template<class Algo>
static void check_with_huge_primes() {
    std::mt19937 rng(424242);
    const std::uint64_t primes[] = { (1ULL << 61) - 1, 4611686018427387847ULL, 2305843009213693951ULL - 1000ULL * 0 };
    for (int iteration = 0; iteration < 60; iteration++) {
        const std::size_t n = 3 + rng() % 5;
        auto edges = oracle::random_edges(rng, n, n + 2 + rng() % 6, false, 5);
        const double expected = oracle::minimum_cycle_basis_weight(n, edges);
        DiGraph g(n);
        for (const auto &e : edges)
            add_edge(e.s, e.t, e.w, g);
        for (std::uint64_t p : primes) {
            if (!parmcb::detail::is_prime_u64(p))
                continue;
            std::vector<DiCycle> cycles;
            const double w = Algo::fixed_prime(g, get(edge_weight, g), std::back_inserter(cycles), p);
            INFO("iteration " << iteration << " p=" << p);
            CHECK(w == doctest::Approx(expected));
            CHECK(parmcb::is_directed_cycle_basis(g, cycles));
        }
    }
}

// fixed prime algorithms, with the integer type of the arithmetic selected by the type of the prime
template<class IntType>
struct LevelGraphWide {
    template<class G, class WM, class Out>
    static double fixed_prime(const G &g, const WM &wm, Out out, std::uint64_t p) {
        return parmcb::mcb_sva_directed_fixed_prime(g, wm, out, static_cast<IntType>(p));
    }
};

template<class IntType>
struct PairPathsWide {
    template<class G, class WM, class Out>
    static double fixed_prime(const G &g, const WM &wm, Out out, std::uint64_t p) {
        return parmcb::mcb_dir_sva_signed(g, wm, static_cast<IntType>(p), out);
    }
};

TEST_CASE("level graph algorithm with huge primes, native 128 bit integers") {
    check_with_huge_primes<LevelGraphWide<WideInt>>();
}

TEST_CASE("level graph algorithm with huge primes, boost 128 bit integers") {
    check_with_huge_primes<LevelGraphWide<BoostInt128>>();
}

TEST_CASE("first and second paths algorithm with huge primes, native 128 bit integers") {
    check_with_huge_primes<PairPathsWide<WideInt>>();
}

TEST_CASE("first and second paths algorithm with huge primes, boost 128 bit integers") {
    check_with_huge_primes<PairPathsWide<BoostInt128>>();
}

#ifdef PARMCB_HAVE_TBB
TEST_CASE("parallel algorithms with huge primes") {
    struct LevelPar {
        static double fixed_prime(const DiGraph &g, std::uint64_t p, std::vector<DiCycle> &cycles) {
            return parmcb::mcb_sva_directed_fixed_prime_tbb(g, get(edge_weight, g), std::back_inserter(cycles), static_cast<WideInt>(p));
        }
    };
    struct PairsPar {
        static double fixed_prime(const DiGraph &g, std::uint64_t p, std::vector<DiCycle> &cycles) {
            return parmcb::mcb_dir_sva_signed_tbb(g, get(edge_weight, g), static_cast<WideInt>(p), std::back_inserter(cycles));
        }
    };
    std::mt19937 rng(5);
    for (int iteration = 0; iteration < 30; iteration++) {
        const std::size_t n = 4 + rng() % 6;
        auto edges = oracle::random_edges(rng, n, n + 3 + rng() % 6, false, 4);
        const double expected = oracle::minimum_cycle_basis_weight(n, edges);
        DiGraph g(n);
        for (const auto &e : edges)
            add_edge(e.s, e.t, e.w, g);
        std::vector<DiCycle> c1, c2;
        CHECK(LevelPar::fixed_prime(g, 4611686018427387847ULL, c1) == doctest::Approx(expected));
        CHECK(PairsPar::fixed_prime(g, 4611686018427387847ULL, c2) == doctest::Approx(expected));
        CHECK(parmcb::is_directed_cycle_basis(g, c1));
        CHECK(parmcb::is_directed_cycle_basis(g, c2));
    }
}
#endif

template<class Kernel>
static void check_wide_monte_carlo_equals_narrow() {
    std::mt19937 rng(11);
    for (int iteration = 0; iteration < 30; iteration++) {
        const std::size_t n = 4 + rng() % 8;
        auto edges = oracle::random_edges(rng, n, n + 3 + rng() % 8, false, 5);
        DiGraph g(n);
        for (const auto &e : edges)
            add_edge(e.s, e.t, e.w, g);
        parmcb::detail::DirectedIndex<DiGraph> index(g);
        if (index.cycle_space_dimension() == 0)
            continue;
        auto weights = parmcb::detail::checked_weights(index, get(edge_weight, g));
        const std::uint64_t seed = rng();
        // the dispatch uses the wide type for large cycle spaces: it must give exactly the same result
        auto narrow = parmcb::detail::mcb_directed_monte_carlo_with<Kernel, DiGraph, decltype(get(edge_weight, g)), std::int64_t>(index, weights, 0.01, seed);
        auto wide = parmcb::detail::mcb_directed_monte_carlo_with<Kernel, DiGraph, decltype(get(edge_weight, g)), WideInt>(index, weights, 0.01, seed);
        auto boost128 = parmcb::detail::mcb_directed_monte_carlo_with<Kernel, DiGraph, decltype(get(edge_weight, g)), BoostInt128>(index, weights, 0.01, seed);
        CHECK(narrow.success);
        CHECK(narrow.weight == wide.weight);
        CHECK(narrow.weight == boost128.weight);
        CHECK(narrow.cycles == wide.cycles);
        CHECK(narrow.cycles == boost128.cycles);
    }
}

TEST_CASE("randomized algorithm gives the same result in narrow and wide integers, level graph") {
    check_wide_monte_carlo_equals_narrow<parmcb::detail::LevelGraphKernel>();
}

TEST_CASE("randomized algorithm gives the same result in narrow and wide integers, first and second paths") {
    check_wide_monte_carlo_equals_narrow<parmcb::detail::PairPathsKernel>();
}

/*
 * Largest cycle space dimension for which the range of the analysis fits. The condition is monotone in d.
 */
template<class P>
static std::size_t largest_dimension_fitting() {
    std::size_t lo = 1, hi = std::size_t(1) << 40;
    while (lo + 1 < hi) {
        const std::size_t mid = lo + (hi - lo) / 2;
        if (parmcb::detail::desired_prime_range_fits<P>(mid))
            lo = mid;
        else
            hi = mid;
    }
    return lo;
}

TEST_CASE("exact limits of the cycle space dimension for each integer type") {
    using namespace parmcb::detail;
    const std::size_t d32 = largest_dimension_fitting<std::int32_t>();
    const std::size_t d64 = largest_dimension_fitting<std::int64_t>();
    const std::size_t d128 = largest_dimension_fitting<WideInt>();
    const std::size_t dboost = largest_dimension_fitting<BoostInt128>();
    MESSAGE("largest cycle space dimension: int32 " << d32 << ", int64 " << d64 << ", 128 bit " << d128);

    // these are the numbers promised by the documentation
    CHECK(d32 >= 10);
    CHECK(d32 < 30);
    CHECK(d64 >= 2000);
    CHECK(d64 < 3000);
    CHECK(d128 >= 60000000);
    CHECK(d128 < 70000000);
    CHECK(dboost == d128);

    // at the limit the largest prime fits, and one more makes the range not fit
    for (std::size_t d : { d32, d64, d128 }) {
        CHECK(d >= 1);
    }
    CHECK(desired_prime_range_fits<std::int64_t>(d64));
    CHECK(!desired_prime_range_fits<std::int64_t>(d64 + 1));
    CHECK(desired_prime_range_fits<WideInt>(d128));
    CHECK(!desired_prime_range_fits<WideInt>(d128 + 1));

    // and the largest prime is smaller than the type allows, so that the squares do not overflow
    std::mt19937_64 rng(3);
    for (int i = 0; i < 20; i++) {
        const std::uint64_t p = static_cast<std::uint64_t>(random_prime<std::int64_t>(d64, rng));
        CHECK(static_cast<WideUInt>(p) * p <= static_cast<WideUInt>(std::numeric_limits<std::int64_t>::max()));
        const std::uint64_t q = static_cast<std::uint64_t>(random_prime<WideInt>(d128, rng));
        CHECK(q <= absolute_max_prime());
    }
}

TEST_CASE("primality test agrees with an independent implementation on random numbers") {
    using boost::multiprecision::cpp_int;
    std::mt19937_64 rng(2026);
    // numbers of every size up to 64 bits, including the numbers close to the limits of the algorithms
    for (int bits = 2; bits <= 64; bits++) {
        for (int i = 0; i < 150; i++) {
            std::uint64_t n = rng();
            if (bits < 64)
                n &= (std::uint64_t(1) << bits) - 1;
            n |= std::uint64_t(1) << (bits - 1);
            n |= 1; // odd numbers are the interesting ones
            const bool expected = boost::multiprecision::miller_rabin_test(cpp_int(n), 30);
            if (parmcb::detail::is_prime_u64(n) != expected) {
                FAIL("disagreement at " << n << ", expected prime=" << expected);
            }
        }
    }
    // products of two primes of about 31 bits, which are the hardest for the test
    for (int i = 0; i < 300; i++) {
        std::uint64_t a, b;
        do {
            a = (rng() & 0x7FFFFFFFULL) | 0x40000000ULL;
        } while (!parmcb::detail::is_prime_u64(a));
        do {
            b = (rng() & 0x7FFFFFFFULL) | 0x40000000ULL;
        } while (!parmcb::detail::is_prime_u64(b));
        CHECK(!parmcb::detail::is_prime_u64(a * b));
    }
}

TEST_CASE("the same prime gives the same cycles in every integer type") {
    std::mt19937 rng(77);
    for (int iteration = 0; iteration < 30; iteration++) {
        const std::size_t n = 4 + rng() % 8;
        auto edges = oracle::random_edges(rng, n, n + 3 + rng() % 8, false, 4);
        DiGraph g(n);
        for (const auto &e : edges)
            add_edge(e.s, e.t, e.w, g);
        const std::int64_t p = 1000000007;
        auto weight = get(edge_weight, g);

        std::vector<DiCycle> a, b, c, d, e;
        const double w1 = parmcb::mcb_sva_directed_fixed_prime(g, weight, std::back_inserter(a), p);
        const double w2 = parmcb::mcb_sva_directed_fixed_prime(g, weight, std::back_inserter(b), WideInt(p));
        const double w3 = parmcb::mcb_sva_directed_fixed_prime(g, weight, std::back_inserter(c), BoostInt128(p));
        const double w4 = parmcb::mcb_sva_directed_fixed_prime(g, weight, std::back_inserter(d), boost::multiprecision::cpp_int(p));
        const double w5 = parmcb::mcb_sva_directed_fixed_prime(g, weight, std::back_inserter(e), std::int64_t(p));
        CHECK(w1 == w2);
        CHECK(w1 == w3);
        CHECK(w1 == w4);
        CHECK(w1 == w5);
        CHECK(a == b);
        CHECK(a == c);
        CHECK(a == d);

        std::vector<DiCycle> f, g2, h;
        parmcb::mcb_dir_sva_signed(g, weight, p, std::back_inserter(f));
        parmcb::mcb_dir_sva_signed(g, weight, WideInt(p), std::back_inserter(g2));
        parmcb::mcb_dir_sva_signed(g, weight, boost::multiprecision::cpp_int(p), std::back_inserter(h));
        CHECK(f == g2);
        CHECK(f == h);
    }
}

TEST_CASE("first and second paths with an arbitrary precision prime, beyond 64 bits") {
    // 2^89 - 1 is a Mersenne prime
    const boost::multiprecision::cpp_int p = (boost::multiprecision::cpp_int(1) << 89) - 1;
    std::mt19937 rng(8);
    for (int iteration = 0; iteration < 25; iteration++) {
        const std::size_t n = 3 + rng() % 5;
        auto edges = oracle::random_edges(rng, n, n + 2 + rng() % 6, false, 5);
        const double expected = oracle::minimum_cycle_basis_weight(n, edges);
        DiGraph g(n);
        for (const auto &e : edges)
            add_edge(e.s, e.t, e.w, g);
        std::vector<DiCycle> cycles;
        const double w = parmcb::mcb_dir_sva_signed(g, get(edge_weight, g), p, std::back_inserter(cycles));
        CHECK(w == doctest::Approx(expected));
        CHECK(parmcb::is_directed_cycle_basis(g, cycles));
    }
}

TEST_CASE("level graph algorithm rejects primes it cannot handle instead of overflowing") {
    DiGraph g(3);
    add_edge(0, 1, 1.0, g);
    add_edge(1, 2, 1.0, g);
    add_edge(2, 0, 1.0, g);
    std::vector<DiCycle> cycles;
    const boost::multiprecision::cpp_int p = (boost::multiprecision::cpp_int(1) << 89) - 1;
    CHECK_THROWS_AS(parmcb::mcb_sva_directed_fixed_prime(g, get(edge_weight, g), std::back_inserter(cycles), p), std::invalid_argument);
    CHECK(cycles.empty());
}

TEST_CASE("public randomized API widens the integer type on its own, and gives the same result") {
    // With 32 bit integers the range of primes fits only for tiny cycle spaces, so most graphs here are computed
    // with 128 bit integers. The result must not depend on that.
    using parmcb::detail::desired_prime_range_fits;
    CHECK(desired_prime_range_fits<std::int32_t>(5));
    CHECK(!desired_prime_range_fits<std::int32_t>(40));

    std::mt19937 rng(31);
    int widened = 0, narrow = 0;
    for (int iteration = 0; iteration < 40; iteration++) {
        const std::size_t n = 5 + rng() % 14;
        const std::size_t m = n - 1 + 1 + rng() % 40; // cycle space dimension between 1 and 40
        DiGraph g(n);
        auto weight = get(edge_weight, g);
        for (std::size_t i = 1; i < n; i++)
            add_edge(rng() % i, i, 1.0 + rng() % 5, g);
        for (std::size_t i = n - 1; i < m; i++) {
            std::size_t a = rng() % n, b = rng() % n;
            if (a != b)
                add_edge(a, b, 1.0 + rng() % 5, g);
        }
        parmcb::detail::DirectedIndex<DiGraph> index(g);
        const std::size_t d = index.cycle_space_dimension();
        (desired_prime_range_fits<std::int32_t>(d) ? narrow : widened)++;

        std::vector<DiCycle> c32, c64, p32, p64;
        const std::uint64_t seed = rng();
        const double w32 = parmcb::mcb_sva_directed<DiGraph, decltype(weight), std::back_insert_iterator<std::vector<DiCycle>>, std::int32_t>(g, weight, std::back_inserter(c32), 0.05, seed);
        const double w64 = parmcb::mcb_sva_directed(g, weight, std::back_inserter(c64), 0.05, seed);
        const double q32 = parmcb::mcb_dir_sva_signed_monte_carlo<DiGraph, decltype(weight), std::back_insert_iterator<std::vector<DiCycle>>, std::int32_t>(g, weight, std::back_inserter(p32), 0.05, seed);
        const double q64 = parmcb::mcb_dir_sva_signed_monte_carlo(g, weight, std::back_inserter(p64), 0.05, seed);
        INFO("iteration " << iteration << " d=" << d);
        CHECK(w32 == w64);
        CHECK(c32 == c64);
        CHECK(q32 == q64);
        CHECK(p32 == p64);
        CHECK(parmcb::is_directed_cycle_basis(g, c32));
        CHECK(parmcb::is_directed_cycle_basis(g, p32));
    }
    // both paths were exercised
    CHECK(widened > 10);
    CHECK(narrow > 0);
}

TEST_CASE("many vertices together with a huge prime") {
    // The levels of the graph with p levels are identified together with the vertices. With many vertices and a huge
    // prime a pair (level, vertex) cannot be packed in a 64 bit number. Many vertices on a path, and a few chords.
    const std::size_t n = 2500;
    std::mt19937 rng(9);
    std::vector<oracle::EdgeSpec> edges;
    for (std::size_t i = 1; i < n; i++)
        edges.push_back(oracle::EdgeSpec { i - 1, i, static_cast<double>(1 + rng() % 4) });
    for (int i = 0; i < 6; i++) {
        std::size_t a = rng() % n, b = rng() % n;
        if (a != b)
            edges.push_back(oracle::EdgeSpec { a, b, static_cast<double>(1 + rng() % 40) });
    }
    DiGraph g(n);
    for (const auto &e : edges)
        add_edge(e.s, e.t, e.w, g);
    const double expected = oracle::minimum_cycle_basis_weight(n, edges);

    std::vector<DiCycle> c1, c2;
    const std::uint64_t p = 4611686018427387847ULL; // 2^62 - 57, times 2500 is far above 2^64
    CHECK(static_cast<WideUInt>(p) * n > (static_cast<WideUInt>(1) << 64));
    CHECK(parmcb::mcb_sva_directed_fixed_prime(g, get(edge_weight, g), std::back_inserter(c1), WideInt(p)) == doctest::Approx(expected));
    CHECK(parmcb::mcb_dir_sva_signed(g, get(edge_weight, g), WideInt(p), std::back_inserter(c2)) == doctest::Approx(expected));
    CHECK(parmcb::is_directed_cycle_basis(g, c1));
    CHECK(parmcb::is_directed_cycle_basis(g, c2));
}
