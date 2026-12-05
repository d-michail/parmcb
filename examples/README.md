# Examples

Small programs which show how to use the library. Every one is a complete program, built and run by `ctest` together
with the tests, so they always work with the current version of the library. They use the graph types of the Boost Graph
Library, and only need `#include <parmcb/parmcb.hpp>` (and `<parmcb/mpi/parmcb.hpp>` for MPI).

Build them with the rest of the library, they are on by default (`-DPARMCB_BUILD_EXAMPLES=OFF` turns them off):

```
cmake ../parmcb -DCMAKE_BUILD_TYPE=Release
make
./example_sequential
ctest -R example
```

Most of them create a random graph with the helper `common.hpp`, which gives the same graph on every machine, so the
numbers below are the ones you get. Every program checks its own results and fails if they are wrong.

| Program | What it shows |
|---|---|
| [sequential.cpp](sequential.cpp) | The first program: a graph with weights, and a minimum cycle basis. |
| [parallel_tbb.cpp](parallel_tbb.cpp) | The parallel algorithms with TBB, and how to limit the threads. |
| [unweighted.cpp](unweighted.cpp) | Unweighted graphs, multiple edges and self loops. |
| [directed.cpp](directed.cpp) | Directed graphs, and the random prime of the algorithm. |
| [approximation.cpp](approximation.cpp) | Faster algorithms with a bound on the weight. |
| [binary_search.cpp](binary_search.cpp) | The fastest exact algorithm, which is randomized, and how to make it always correct. |
| [certificate.cpp](certificate.cpp) | Proof that a basis is a minimum one, which anybody can check. |
| [read_dimacs.cpp](read_dimacs.cpp) | A graph from a file. |
| [mpi.cpp](mpi.cpp) | A cluster, with MPI. |
| [profiling.cpp](profiling.cpp) | Measurements of the parts of an algorithm, for experiments. |

## Sequential execution

The graph is an `adjacency_list` with a weight on every edge, and a cycle is a list of edges.

```
typedef adjacency_list<vecS, vecS, undirectedS, no_property, property<edge_weight_t, double>> Graph;
...
std::list<std::list<Edge>> cycles;
double mcb_weight = parmcb::mcb_sva_signed(graph, weight, std::back_inserter(cycles));
```

```
MCB weight = 120
MCB cycles
(0,1) (1,2) (3,7) (3,4) (6,9) (4,5) (0,5) (2,6) (7,8) (8,9)
(0,1) (1,2) (2,3) (3,4) (4,5) (0,5)
```

The algorithms need a graph without multiple edges and self loops, which can be handled with a wrapper (see the
unweighted example). The weights must be positive.

## Parallel execution

All the algorithms for undirected graphs find a minimum cycle basis, so they find the same weight, and only the speed
differs. Add `_tbb` to use all the cores. Call `parmcb::set_global_tbb_concurrency(n)` to use fewer. The example takes
the number of threads as an argument.

```
Graph with 250 vertices and 700 edges
mcb_sva_signed: weight 8759, 451 cycles, ... s
mcb_sva_signed_tbb: weight 8759, 451 cycles, ... s
mcb_sva_fvs_trees_tbb: weight 8759, 451 cycles, ... s
mcb_sva_iso_trees_tbb: weight 8759, 451 cycles, ... s
mcb_sva_horton_trees_tbb: weight 8759, 451 cycles, ... s
```

## Unweighted graphs

`mcb_sva_signed_unweighted` has no weights and is faster, and it works directly on graphs with multiple edges and
self loops. A weighted algorithm needs `add_multiple_edges_and_self_loops_support` around it for such graphs. The result
is the total length.

```
Unweighted: 6 cycles of total length 19
 0-3 0-1 3-4 1-4
 ...
 0-1 0-1
 4-4
Weighted with the wrapper: weight 19
```

## Directed graphs

A cycle of a directed graph is a cycle of the underlying undirected graph, and every edge is followed or taken against its
direction. A cycle is a list of pairs of an edge and a coefficient, +1 or -1. The algorithm computes modulo a random prime:
the result is always a cycle basis, and a minimum one with probability at least `1 - error`. The seed makes a run
repeatable. A prime can also be given, of any integer type up to the limit which the code checks.

```
mcb_sva_directed: weight 1548, 91 cycles
mcb_sva_directed_tbb: weight 1548
mcb_sva_directed_fixed_prime: weight 1548
First cycle: +3->4 +4->41 +41->3
```

## Approximation

The (2k-1)-approximation builds a spanner of the graph and runs the exact algorithm on it, for undirected and directed
graphs. With k = 1 it is exact. The landmark algorithm is a 2-approximation for undirected graphs, and its bound holds
whatever the seed, which only chooses the landmarks. The bounds are guaranteed (for the directed graphs with probability
`1 - error`), and the weights are usually much closer to the minimum.

```
Undirected graph, minimum weight 3998
  k = 1: weight 3998 (at most 1 times 3998)
  k = 2: weight 4078 (at most 3 times 3998)
  k = 3: weight 4314 (at most 5 times 3998)
  landmarks: weight 3998 (at most 2 times 3998)
Directed graph, minimum weight 1543
  k = 2: weight 1572 (at most 3 times 1543)
  ...
```

## Binary search over the isometric cycles

The fastest exact algorithm. It is randomized: the result is always a cycle basis, and a minimum one with probability at
least `1 - error` (1e-6 by default). The same seed gives the same cycles, also with TBB. For undirected graphs the result
can be certified and checked, and the algorithm repeated with another seed if the check fails, so it never returns a
wrong answer, and only the running time is random.

```
mcb_sva_signed: weight 10978
mcb_sva_iso_binary_search: weight 10978, with TBB 10978
Las Vegas with error 0.5: weight 10978 after 1 attempt(s)
```

## Certificates

The certified algorithms output a support vector for every cycle. `check_minimum_cycle_basis` checks that the cycles are a
basis, that every cycle has an odd intersection with its vector, and that no lighter cycle has an odd intersection with it,
without using the algorithm, which proves that the basis is a minimum one. It says why a basis is not accepted.

```
Weight 2218, 121 cycles and 121 support vectors
Checker: a minimum cycle basis
Checker for the changed cycles: there is a cycle with an odd intersection with a vector of the certificate which is lighter than the cycle of the basis
```

## Graphs from files

`parmcb::read_dimacs_from_file` reads the DIMACS format, which the demos in `src` also use. The vertices are numbered from
one in the file and from zero in the graph. See [data/example.gr](data/example.gr).

```
Graph with 9 vertices and 12 edges
MCB weight 26, the cycles (the vertices are numbered from zero):
 0-1 3-4 0-3 1-4
 ...
```

## MPI

All the processes build the same graph and call the algorithm. The cycles are output at the process of rank 0, and every
process returns the weight. The algorithms with `_tbb_mpi` also use the cores of every process.

```
mpirun -np 4 ./example_mpi
```

```
2 processes: weight 7538, 401 cycles
approximation with k = 2: weight 7607
```

## Measurements

When the library is built with `-DPARMCB_PROFILING=ON` (`example_profiling` is built then), the times of the phases of an
algorithm, counters of operations, the time of every iteration, and information about the run and the machine (the
compiler and its flags, the version of the code, the threads and the cores) are written to a JSON file. Without the option
the library is exactly the one without them, and there is no cost. See `include/parmcb/profile.hpp`.

```
MCB weight 11776
Written profile.json (49586 bytes)
```

Happy coding!
