#ifndef PARMCB_PROFILE_HPP_
#define PARMCB_PROFILE_HPP_

//    Copyright (C) Dimitrios Michail 2019 - 2026.
// Distributed under the Boost Software License, Version 1.0.
//    (See accompanying file LICENSE_1_0.txt or copy at
//          https://www.boost.org/LICENSE_1_0.txt)

/**
 * \file profile.hpp
 *
 * Measurements of the parts of the algorithms, for experiments.
 *
 * Everything here is compiled only when PARMCB_PROFILING is defined (the CMake option PARMCB_PROFILING). Without it
 * all the macros expand to nothing, there is no code and no data, and the library is exactly the one without this
 * file. The following are measured.
 *
 *  - Phases: the wall clock time of the parts of an algorithm, for example the search of the shortest cycle and the
 *    update of the support vectors. A phase is timed only by the thread which runs the main loop, outside the
 *    parallel regions, so that the times of the threads are not added up. Phases do not nest in themselves, but a
 *    phase may contain others (the phase TOTAL contains all).
 *  - Counters: numbers of operations, for example the number of arcs which are scanned by the shortest path searches.
 *    They do not depend on the machine. The loops add to local variables, which are added to the counters once at the
 *    end of a search.
 *  - Iterations: the times of the phases for every iteration of the main loop.
 *  - Information about the run and the machine: the compiler and its flags, the version of the code, the number of
 *    threads, the processors which the process may use (this shows the binding of an MPI process to cores), the
 *    graph, and the algorithm.
 *
 * Use
 *
 *     parmcb::profile::reset();
 *     parmcb::profile::set_info("graph", "w600.gr");
 *     ... run the algorithm ...
 *     parmcb::profile::write("run.json");     // for MPI use a different file for every process: write_rank()
 */

#include <parmcb/config.hpp>

#ifdef PARMCB_PROFILING

#include <algorithm>
#include <array>
#include <atomic>
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <ctime>
#include <fstream>
#include <map>
#include <mutex>
#include <sstream>
#include <string>
#include <thread>
#include <vector>

#if defined(__linux__)
#include <sched.h>
#include <unistd.h>
#endif

#ifdef PARMCB_HAVE_TBB
#include <tbb/global_control.h>
#include <tbb/version.h>
#endif

namespace parmcb {

namespace profile {

/** The parts of the algorithms which are timed. */
enum Phase {
    PHASE_TOTAL = 0,       ///< the whole algorithm
    PHASE_INDEX,           ///< indexing of the graph, and creation of the support vectors
    PHASE_SETUP,           ///< the structures of the searches: shortest path trees and candidate cycles, or search graph
    PHASE_HEURISTIC,       ///< the choice of the support vector, which is the sparsest
    PHASE_SEARCH,          ///< the search of the shortest cycle which is not orthogonal to the support vector
    PHASE_PARITY_UPDATE,   ///< (part of the search of the algorithms with trees) the update of the parities of the trees
    PHASE_CANDIDATE_SCAN,  ///< (part of the search of the algorithms with trees) the scan of the candidate cycles
    PHASE_SUPPORT_UPDATE,  ///< the update of the support vectors
    PHASE_OUTPUT,          ///< the output of the cycle
    PHASE_MPI_SCATTER,     ///< communication, the distribution of the candidate cycles
    PHASE_MPI_BROADCAST,   ///< communication, from the root to the others
    PHASE_MPI_REDUCE,      ///< communication, from the others to the root
    PHASE_APPROX_TOTAL,    ///< (approximation algorithms) the exact algorithm on the spanner and the other cycles, without the construction of the spanner
    PHASE_SPANNER_BUILD,   ///< (approximation algorithms) the construction of the spanner
    PHASE_SPANNER_EXACT,   ///< (approximation algorithms) the exact algorithm on the spanner
    PHASE_SPANNER_EXTEND,  ///< (approximation algorithms) the cycles of the edges which are not in the spanner
    PHASE_COMBINATIONS,    ///< (binary search algorithms) the random linear combinations of the isometric cycles
    PHASE_COUNT
};

/** The operations which are counted. */
enum Counter {
    COUNTER_ITERATIONS = 0,         ///< iterations of the main loop (cycles of the basis)
    COUNTER_SEARCHES,               ///< searches of a shortest path or cycle from a vertex or a tree
    COUNTER_FRONTIER_SCANS,         ///< vertices which are taken from the queue of a search
    COUNTER_ARCS_SCANNED,           ///< arcs which are examined by the searches
    COUNTER_QUEUE_PUSHES,           ///< vertices which are inserted into the queue of a search
    COUNTER_QUEUE_UPDATES,          ///< decreases of the key of a vertex in the queue of a search
    COUNTER_TREES_BUILT,            ///< shortest path trees which are built
    COUNTER_CANDIDATES,             ///< candidate cycles which exist
    COUNTER_CANDIDATES_SCANNED,     ///< candidate cycles which are examined while looking for an odd one
    COUNTER_SUPPORT_UPDATES,        ///< support vectors which are changed
    COUNTER_SPANNER_EDGES,          ///< (approximation algorithms) edges of the spanner
    COUNTER_NON_SPANNER_EDGES,      ///< (approximation algorithms) edges which are not in the spanner
    COUNTER_HOP_CHECKS,             ///< (approximation algorithms) bounded searches which decide if an edge is added to the spanner
    COUNTER_EXTEND_SEARCHES,        ///< (approximation algorithms) shortest path searches for the edges which are not in the spanner
    COUNTER_BS_DECISIONS,           ///< (binary search algorithms) decisions of the binary searches, left or right
    COUNTER_BS_FALLBACKS,           ///< (binary search algorithms) searches which found no cycle and were repeated by a linear scan
    COUNTER_COUNT
};

inline const char *phase_name(int p) {
    static const char *names[PHASE_COUNT] = { "total", "index", "setup", "heuristic", "search", "parity_update",
            "candidate_scan", "support_update", "output",
            "mpi_scatter", "mpi_broadcast", "mpi_reduce",
            "approx_total", "spanner_build", "spanner_exact", "spanner_extend", "combinations" };
    return names[p];
}

inline const char *counter_name(int c) {
    static const char *names[COUNTER_COUNT] = { "iterations", "searches", "frontier_scans", "arcs_scanned",
            "queue_pushes", "queue_updates", "trees_built", "candidates", "candidates_scanned", "support_updates",
            "spanner_edges", "non_spanner_edges", "hop_checks", "extend_searches", "bs_decisions", "bs_fallbacks" };
    return names[c];
}

/** The measurements of one process. */
class Recorder {
public:
    typedef std::chrono::steady_clock Clock;

    static Recorder &instance() {
        static Recorder r;
        return r;
    }

    void reset() {
        std::lock_guard<std::mutex> lock(_mutex);
        for (auto &x : _ns)
            x.store(0, std::memory_order_relaxed);
        for (auto &x : _calls)
            x.store(0, std::memory_order_relaxed);
        for (auto &stripe : _counters)
            for (auto &x : stripe.value)
                x.store(0, std::memory_order_relaxed);
        _iterations.clear();
        _last.fill(0);
        _info.clear();
    }

    void add_time(int phase, std::uint64_t ns) {
        _ns[phase].fetch_add(ns, std::memory_order_relaxed);
        _calls[phase].fetch_add(1, std::memory_order_relaxed);
    }

    void add_count(int counter, std::uint64_t n) {
        // every thread adds to its own stripe, which is on its own cache lines, and they are summed when read
        thread_local const unsigned stripe = next_stripe().fetch_add(1, std::memory_order_relaxed) % STRIPES;
        _counters[stripe].value[counter].fetch_add(n, std::memory_order_relaxed);
    }

    /** The end of an iteration of the main loop: the times of the phases since the previous call are recorded. */
    void mark_iteration() {
        std::lock_guard<std::mutex> lock(_mutex);
        std::array<std::uint64_t, PHASE_COUNT> row;
        for (int p = 0; p < PHASE_COUNT; p++) {
            const std::uint64_t now = _ns[p].load(std::memory_order_relaxed);
            row[p] = now - _last[p];
            _last[p] = now;
        }
        _iterations.push_back(row);
    }

    void set_info(const std::string &key, const std::string &value) {
        std::lock_guard<std::mutex> lock(_mutex);
        _info[key] = value;
    }

    std::uint64_t counter(int c) const {
        return counter_total(c);
    }

    double seconds(int p) const {
        return static_cast<double>(_ns[p].load(std::memory_order_relaxed)) * 1e-9;
    }

    std::uint64_t calls(int p) const {
        return _calls[p].load(std::memory_order_relaxed);
    }

    std::size_t iterations_recorded() const {
        std::lock_guard<std::mutex> lock(_mutex);
        return _iterations.size();
    }

    std::string to_json(bool with_iterations = true) const {
        std::lock_guard<std::mutex> lock(_mutex);
        std::ostringstream out;
        out.precision(9);
        out << "{\n  \"format\": \"parmcb-profile-1\",\n";
        out << "  \"environment\": {";
        bool first = true;
        auto env = environment();
        for (const auto &kv : env) {
            out << (first ? "\n    " : ",\n    ") << quote(kv.first) << ": " << quote(kv.second);
            first = false;
        }
        out << "\n  },\n  \"info\": {";
        first = true;
        for (const auto &kv : _info) {
            out << (first ? "\n    " : ",\n    ") << quote(kv.first) << ": " << quote(kv.second);
            first = false;
        }
        out << "\n  },\n  \"phases\": {";
        for (int p = 0; p < PHASE_COUNT; p++) {
            out << (p == 0 ? "\n    " : ",\n    ") << quote(phase_name(p)) << ": {\"seconds\": "
                    << static_cast<double>(_ns[p].load()) * 1e-9 << ", \"calls\": " << _calls[p].load() << "}";
        }
        out << "\n  },\n  \"counters\": {";
        for (int c = 0; c < COUNTER_COUNT; c++) {
            out << (c == 0 ? "\n    " : ",\n    ") << quote(counter_name(c)) << ": " << counter_total(c);
        }
        out << "\n  }";
        if (with_iterations) {
            out << ",\n  \"iteration_columns\": [";
            for (int p = 0; p < PHASE_COUNT; p++)
                out << (p == 0 ? "" : ", ") << quote(phase_name(p));
            out << "],\n  \"iteration_seconds\": [";
            for (std::size_t i = 0; i < _iterations.size(); i++) {
                out << (i == 0 ? "\n    [" : ",\n    [");
                for (int p = 0; p < PHASE_COUNT; p++)
                    out << (p == 0 ? "" : ", ") << static_cast<double>(_iterations[i][p]) * 1e-9;
                out << "]";
            }
            out << "\n  ]";
        }
        out << "\n}\n";
        return out.str();
    }

private:
    Recorder() {
        reset();
    }

    static std::string quote(const std::string &s) {
        std::string r = "\"";
        for (char ch : s) {
            switch (ch) {
            case '"': r += "\\\""; break;
            case '\\': r += "\\\\"; break;
            case '\n': r += "\\n"; break;
            case '\t': r += "\\t"; break;
            default:
                if (static_cast<unsigned char>(ch) < 0x20) {
                    char buf[8];
                    std::snprintf(buf, sizeof(buf), "\\u%04x", ch);
                    r += buf;
                } else {
                    r += ch;
                }
            }
        }
        return r + "\"";
    }

    /** What is known about the build and the machine, which is needed to repeat or compare a measurement. */
    static std::map<std::string, std::string> environment() {
        std::map<std::string, std::string> e;
#ifdef __VERSION__
        e["compiler"] = __VERSION__;
#endif
        e["cplusplus"] = std::to_string(static_cast<long>(__cplusplus));
#ifdef NDEBUG
        e["ndebug"] = "true";
#else
        e["ndebug"] = "false";
#endif
#ifdef PARMCB_BUILD_TYPE
        e["build_type"] = PARMCB_BUILD_TYPE;
#endif
#ifdef PARMCB_BUILD_FLAGS
        e["build_flags"] = PARMCB_BUILD_FLAGS;
#endif
#ifdef PARMCB_GIT_COMMIT
        e["git_commit"] = PARMCB_GIT_COMMIT;
#endif
#ifdef PARMCB_GIT_DIRTY
        e["git_dirty"] = PARMCB_GIT_DIRTY;
#endif
        e["hardware_concurrency"] = std::to_string(std::thread::hardware_concurrency());
#if defined(__linux__)
        {
            // the processors which this process may run on: an MPI launcher may bind it to fewer than there are
            cpu_set_t set;
            CPU_ZERO(&set);
            if (sched_getaffinity(0, sizeof(set), &set) == 0)
                e["allowed_cpus"] = std::to_string(CPU_COUNT(&set));
            char host[256];
            if (gethostname(host, sizeof(host)) == 0) {
                host[sizeof(host) - 1] = 0;
                e["hostname"] = host;
            }
        }
#endif
#ifdef PARMCB_HAVE_TBB
        e["tbb_interface_version"] = std::to_string(TBB_INTERFACE_VERSION);
        e["tbb_max_threads"] = std::to_string(
                tbb::global_control::active_value(tbb::global_control::max_allowed_parallelism));
#endif
        const char *keys[] = { "OMPI_COMM_WORLD_RANK", "OMPI_COMM_WORLD_SIZE", "OMPI_COMM_WORLD_LOCAL_SIZE", "OMP_NUM_THREADS",
                "TBB_NUM_THREADS" };
        for (const char *k : keys) {
            const char *v = std::getenv(k);
            if (v != nullptr)
                e[std::string("env_") + k] = v;
        }
        std::time_t now = std::time(nullptr);
        char buf[64];
        if (std::strftime(buf, sizeof(buf), "%Y-%m-%dT%H:%M:%SZ", std::gmtime(&now)) > 0)
            e["timestamp_utc"] = buf;
        return e;
    }

    mutable std::mutex _mutex;
    std::array<std::atomic<std::uint64_t>, PHASE_COUNT> _ns;
    std::array<std::atomic<std::uint64_t>, PHASE_COUNT> _calls;
    static const unsigned STRIPES = 16;
    struct alignas(64) Stripe {
        std::array<std::atomic<std::uint64_t>, COUNTER_COUNT> value;
    };
    static std::atomic<unsigned> &next_stripe() {
        static std::atomic<unsigned> next(0);
        return next;
    }
    std::uint64_t counter_total(int c) const {
        std::uint64_t sum = 0;
        for (const auto &stripe : _counters)
            sum += stripe.value[c].load(std::memory_order_relaxed);
        return sum;
    }
    std::array<Stripe, STRIPES> _counters;
    std::array<std::uint64_t, PHASE_COUNT> _last;
    std::vector<std::array<std::uint64_t, PHASE_COUNT>> _iterations;
    std::map<std::string, std::string> _info;
};

/** Times a phase from the construction to the destruction. */
class ScopedPhase {
public:
    explicit ScopedPhase(int phase) :
            _phase(phase), _start(Recorder::Clock::now()) {
    }
    ~ScopedPhase() {
        stop();
    }
    /** Ends the phase before the end of the scope. */
    void stop() {
        if (_phase >= 0) {
            Recorder::instance().add_time(_phase,
                    static_cast<std::uint64_t>(
                            std::chrono::duration_cast<std::chrono::nanoseconds>(Recorder::Clock::now() - _start).count()));
            _phase = -1;
        }
    }
private:
    ScopedPhase(const ScopedPhase&);
    ScopedPhase& operator=(const ScopedPhase&);
    int _phase;
    Recorder::Clock::time_point _start;
};

/** Counts which are collected by a search in plain variables and added to the counters when the search ends. */
class LocalCounters {
public:
    LocalCounters() {
        _n.fill(0);
    }
    ~LocalCounters() {
        for (int c = 0; c < COUNTER_COUNT; c++)
            if (_n[c] != 0)
                Recorder::instance().add_count(c, _n[c]);
    }
    void add(int counter, std::uint64_t n) {
        _n[counter] += n;
    }
private:
    LocalCounters(const LocalCounters&);
    LocalCounters& operator=(const LocalCounters&);
    std::array<std::uint64_t, COUNTER_COUNT> _n;
};

inline void reset() {
    Recorder::instance().reset();
}

inline void set_info(const std::string &key, const std::string &value) {
    Recorder::instance().set_info(key, value);
}

inline void set_info(const std::string &key, std::uint64_t value) {
    Recorder::instance().set_info(key, std::to_string(value));
}

/** Records the command line of the run, for the output. */
inline void set_command_line(int argc, char **argv) {
    std::string line;
    for (int i = 0; i < argc; i++) {
        if (i > 0)
            line += " ";
        line += argv[i];
    }
    set_info("command_line", line);
}

/** Writes the measurements of this process as JSON. Returns false if the file cannot be written. */
inline bool write(const std::string &filename, bool with_iterations = true) {
    std::ofstream f(filename.c_str());
    if (!f)
        return false;
    f << Recorder::instance().to_json(with_iterations);
    return static_cast<bool>(f);
}

/** The same, for a process of a distributed run: the name of the file gets the rank, as in "run.json.rank3". */
inline bool write_rank(const std::string &filename, int rank, bool with_iterations = true) {
    return write(filename + ".rank" + std::to_string(rank), with_iterations);
}

} // profile

} // parmcb

// phases
#define PARMCB_PHASE(var, phase) ::parmcb::profile::ScopedPhase var(::parmcb::profile::phase)
#define PARMCB_PHASE_END(var) var.stop()
// counters
#define PARMCB_COUNT(counter, n) ::parmcb::profile::Recorder::instance().add_count(::parmcb::profile::counter, (n))
#define PARMCB_LOCAL_COUNTERS(var) ::parmcb::profile::LocalCounters var
#define PARMCB_LOCAL_COUNT(var, counter, n) var.add(::parmcb::profile::counter, (n))
// iterations
#define PARMCB_ITERATION() ::parmcb::profile::Recorder::instance().mark_iteration()
// information
#define PARMCB_INFO(key, value) ::parmcb::profile::set_info((key), (value))
#define PARMCB_PROFILE_RESET() ::parmcb::profile::reset()

#else // PARMCB_PROFILING

#define PARMCB_PHASE(var, phase) do { } while (0)
#define PARMCB_PHASE_END(var) do { } while (0)
#define PARMCB_COUNT(counter, n) do { } while (0)
#define PARMCB_LOCAL_COUNTERS(var) do { } while (0)
#define PARMCB_LOCAL_COUNT(var, counter, n) do { } while (0)
#define PARMCB_ITERATION() do { } while (0)
#define PARMCB_INFO(key, value) do { } while (0)
#define PARMCB_PROFILE_RESET() do { } while (0)

#endif // PARMCB_PROFILING

#endif
