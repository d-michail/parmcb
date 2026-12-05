//    Copyright (C) Dimitrios Michail 2019 - 2026.
// Distributed under the Boost Software License, Version 1.0.
//    (See accompanying file LICENSE_1_0.txt or copy at
//          https://www.boost.org/LICENSE_1_0.txt)

#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"

#include <parmcb/config.hpp>
#include <parmcb/util.hpp>

#ifdef PARMCB_HAVE_TBB
#if TBB_VERSION_MAJOR > 2020
#include <oneapi/tbb/global_control.h>

static std::size_t active_limit() {
    return oneapi::tbb::global_control::active_value(oneapi::tbb::global_control::max_allowed_parallelism);
}

TEST_CASE("the concurrency limit stays in effect after set_global_tbb_concurrency returns") {
    const std::size_t before = active_limit();

    parmcb::set_global_tbb_concurrency(1);
    CHECK(active_limit() == 1);

    // a later call replaces the previous limit
    parmcb::set_global_tbb_concurrency(2);
    CHECK(active_limit() == 2);

    // and a larger one is possible too, it is not stuck at the smallest value requested so far
    parmcb::set_global_tbb_concurrency(before + 1);
    CHECK(active_limit() == before + 1);
}
#endif
#endif
