
# Parallel Minimum Cycle Basis Library

This project implements algorithms to compute exact and approximate *Minimum Cycle Bases* of weighted graphs. 
The library is written in C++-14 using the [Boost Graph](https://www.boost.org/) libraries for the underlying
graph implementation. It supports parallel and distributed execution using the
[TBB (Intel Threading Building Blocks)](https://software.intel.com/en-us/tbb) library
and [MPI](https://www.mpi-forum.org/).

An older package containing several sequential minimum cycle basis algorithms, using the LEDA library, can 
be found at https://github.com/d-michail/mcb.

## Cite

If you use this package please cite the following paper:

- K. Mehlhorn and D. Michail.
   **Implementing Minimum Cycle Basis Algorithms.**
   ACM Journal of Experimental Algorithmics, 11(2):1-14, 2006.
   <i class="far fa-file-pdf"></i> [pdf](https://d-michail.github.io/assets/papers/implMCBjournal.pdf),
   <i class="fas fa-link"></i> [web](https://portal.acm.org/citation.cfm?id=1187436.1216582)

```
@article{mehlhorn2006implementing,
      title={Implementing Minimum Cycle Basis Algorithms},
      author={Mehlhorn, Kurt and Michail, Dimitrios},
      journal={ACM Journal of Experimental Algorithmics},
      volume={11},
      number={2},
      pages={1--14},
      year={2006},
      publisher={ACM},
      doi={10.1145/1187436.1216582},
      url={https://doi.org/10.1145/1187436.1216582},
}
```

Citing software is just as important as citing any other important sources in your research.
If you’re not sure whether or not to cite something, [Shouldacite](http://bit.ly/shouldacite) can help
you decide if you should.

## Algorithms

### Undirected Graphs

The following functions are available which implement different algorithmic variants. All of them use a technique
called _support vector approach_ in order to establish linear independence. Their main differences are how they
compute the actual cycles. 

- signed graph 
   * `mcb_sva_signed`
   * `mcb_sva_signed_tbb`  
   * `mcb_sva_signed_tbb_mpi`
- cycles collection from a feedback vertex set 
   * `mcb_sva_fvs_trees`
   * `mcb_sva_fvs_trees_tbb`
   * `mcb_sva_fvs_trees_mpi`
   * `mcb_sva_fvs_trees_tbb_mpi`
- isometric cycles collection
   * `mcb_sva_iso_trees`
   * `mcb_sva_iso_trees_tbb`
   * `mcb_sva_iso_trees_mpi`
   * `mcb_sva_iso_trees_tbb_mpi`
- Horton's cycles collection, with the shortest path trees of all the vertices. It is the largest collection, and it is
  there as a baseline for the other two, which give the same weight with fewer candidate cycles
   * `mcb_sva_horton_trees`
   * `mcb_sva_horton_trees_tbb`
   * `mcb_sva_horton_trees_mpi`
   * `mcb_sva_horton_trees_tbb_mpi`

All these different implementations support weighted undirected graphs which (a) do not contain self-loops, 
(b) do not contain multiple edges, and (c) all edge weights are positive. If your graph has self-loops or
multiple edges, or zero weight edges, see [Zero weight edges](#zero-weight-edges) below.

### Undirected Graphs (approximation algorithms)

A $(2k-1)$-approximate algorithm for any integer $k \ge 1$. 

- signed graph
  * `approx_mcb_sva_signed`
- cycles collection from a feedback vertex set 
  * `approx_mcb_sva_fvs_trees`
- isometric cycles collection
  * `approx_mcb_sva_iso_trees`

The signed graph variation `approx_mcb_sva_signed`  has time complexity equal to
$O\left(m n^{1+1/k} + \min\left(m^3 + m n^2 \log n,\quad n^{3+3/k}\right)\right)$. The approximation algorithms support weighted 
undirected graphs with positive edge weights. Multiple edges and self-loops are handled correctly by the 
algorithm. If you have zero length edges see [Zero weight edges](#zero-weight-edges) below.



### Unweighted Undirected Graphs

If all edges have the same length, use the functions which do not take a weight map. They find the shortest cycles with
a breadth first search instead of Dijkstra, and with buffers which are allocated once.

- `mcb_sva_signed_unweighted` and `mcb_sva_signed_unweighted_tbb`: an exact minimum cycle basis. The result is
  the sum of the lengths of the cycles, that is the number of edges of the cycles. 
- `approx_mcb_sva_signed_unweighted` and `approx_mcb_sva_signed_unweighted_tbb`: a $(2k-1)$-approximate basis for any
  integer $k \ge 1$, with the spanner algorithm of the paper, as for directed graphs below. For $k = 1$ it is exact.

The cycles are output as a `std::list<Edge>` each.
Unlike the weighted algorithms, these support multiple edges and self-loops directly. The graph can be of any Boost
graph type with a vertex index, the direction of the edges is ignored.
The demo `mcb-unweighted-dimacs` reads a graph in DIMACS format, ignoring the weights.

### Directed Graphs

A cycle of a directed graph is a cycle of the underlying undirected graph where every edge is traversed
either along or against its direction. It is a vector in $\mathbb{Q}^m$ with coefficient $+1$ for edges traversed along
their direction and $-1$ for edges traversed against it. A minimum cycle basis is a basis of the cycle space over $\mathbb{Q}$
of minimum total weight.

Two variations of a randomized (Monte-Carlo) algorithm are available. Both compute the cycle space over $\mathbb{Z}_p$ for a
random prime $p$, and find in every iteration the shortest cycle which is not orthogonal to a support vector.

- `mcb_sva_directed`: finds the shortest cycle by running Dijkstra on a graph with p levels per vertex. 
  The function `mcb_sva_directed_fixed_prime` uses a prime provided by the caller.
- `mcb_dir_sva_signed`: finds the shortest cycle by using for every pair of vertices a first shortest path and
  a second shortest path with a different residue modulo p. The function takes a prime provided by the caller,
  while `mcb_dir_sva_signed_monte_carlo` chooses random primes.

Both are also available in parallel versions, using TBB, with the suffix `_tbb`: `mcb_sva_directed_tbb`,
`mcb_sva_directed_fixed_prime_tbb`, `mcb_dir_sva_signed_tbb` and `mcb_dir_sva_signed_monte_carlo_tbb`. The shortest
cycle searches from the different vertices and the updates of the support vectors are executed in parallel. A parallel
version returns exactly the same cycles as the corresponding sequential version.

The randomized versions take the acceptable error probability, the probability that the result is not a minimum
cycle basis. If the error is not given it defaults to $3/8$.

The output is a sequence of cycles, each one a `std::list<std::pair<Edge, int>>` where the integer is the coefficient 
of the edge, `+1` or `-1`. Both versions support multiple edges, anti-parallel edges and self-loops, and work on any
Boost graph with a vertex index, for example `adjacency_list<vecS, vecS, directedS>`. All edge weights must be positive, for zero weights see
[Zero weight edges](#zero-weight-edges).
The arithmetic is modulo a prime $p$, which is chosen at random from a range of size about $128 d^2 \log d$, where $d$ is the
dimension of the cycle space, and $p^2$ must fit in the integer
type used. The default 64-bit type is enough for $d$ up to 2046. For larger cycle spaces the algorithms with a random
prime (`mcb_sva_directed` and `mcb_dir_sva_signed_monte_carlo`, with their `_tbb` variants) switch to 128-bit integers
on their own, up to $d$ around 67 million. The result does not depend on the integer
type. The 128-bit type is native on GCC and Clang, and a type of
Boost.Multiprecision otherwise, e.g. on MSVC. Define `PARMCB_NO_NATIVE_INT128` to select the latter
on any compiler.

A prime provided by the caller is checked: it must be prime, and its square must fit in the integer type used, with
at most $2^{62}$ for the level graph algorithm. Otherwise `std::invalid_argument` is thrown. Functions which take a prime and an integer type can use any built-in integer
type, the 128-bit types, or `boost::multiprecision::cpp_int` for the first and second paths algorithm.

#### Approximate minimum cycle basis of directed graphs

For large graphs the exact algorithms are expensive. The functions `approx_mcb_sva_directed` and
`approx_mcb_dir_sva_signed_monte_carlo`, with the fixed prime versions `approx_mcb_sva_directed_fixed_prime` and
`approx_mcb_dir_sva_signed`, and the parallel versions with the suffix `_tbb`, compute for any integer $k \ge 1$ a cycle
basis with weight at most $2k-1$ times the minimum, by running the exact algorithm on a much smaller graph, a
$(2k-1)$-spanner of the underlying undirected graph. For every edge outside the spanner, the cycle made by the edge
and a shortest path in the spanner is added. For $k = 1$ the result is an exact minimum cycle basis. The algorithm
is described in the paper

> T. Kavitha, K. Mehlhorn, D. Michail. New approximation algorithms for minimum cycle bases of graphs.
> Algorithmica 59(4):471-488, 2011. (Preliminary version in STACS 2007.)

in the extension to directed graphs of the paper (Theorem 3 there). The spanner has $O(n^{1+1/k})$ edges. The
function takes the parameter $k$ after the weight map. The result is always a cycle basis. The bound on its weight holds
with probability at least $1 - \mathit{error}$, as the exact algorithm on the spanner is randomized. The edge weights must be
positive, and multiple edges, anti-parallel edges and loops are supported. For example
`mcb-directed-dimacs --k 2 graph.gr` computes a $3$-approximation.

The function `is_directed_cycle_basis` (and `is_undirected_cycle_basis` for undirected graphs) from `verify.hpp`
checks that a result is a cycle basis. It cannot check that it has minimum weight.

Demo programs are included which read a graph in DIMACS format and compute a minimum cycle basis. The program
`mcb-directed-dimacs` handles directed graphs, try `mcb-directed-dimacs --help`.


### Zero weight edges

The algorithms need positive weights. The functions `mcb_with_zero_weights` (undirected graphs) and
`mcb_dir_with_zero_weights` (directed graphs) from `zero_weights.hpp` support zero weight edges (and also
self-loops and multiple edges) for any of the algorithms above, exact or approximate. They contract a spanning forest of the zero weight edges and run
the algorithm you give on the smaller graph, which has only positive weights. The cycles found are lifted back
to the original graph by adding the paths of the forest. This is exact: the cycle spaces of the two graphs are
isomorphic with the same weights, so a minimum cycle basis of the contracted graph gives one of the original
graph of the same weight, and the guarantee of an approximation algorithm is also preserved.

```cpp
std::vector<std::list<Edge>> cycles;
double w = parmcb::mcb_with_zero_weights(g, weight_map, std::back_inserter(cycles),
    [](const auto &h, const auto &wh, auto out) { return parmcb::mcb_sva_signed(h, wh, out); },
    parmcb::reduced_graph::simple);
```

The algorithm is any callable which takes the contracted graph, its weight map and an output iterator. Extra
arguments such as `k`, the error or a seed are captured by the lambda. The cycles are given with the edges of the
original graph, as `std::list<Edge>` (undirected) or `std::list<std::pair<Edge, int>>` with coefficients
`+1` and `-1` (directed), and the returned weight is computed with the original weights.

The last argument selects the graph given to the algorithm. With `reduced_graph::multigraph`, the default, self-loops
and parallel edges of the contracted graph are kept, which the directed algorithms and the approximate ones support.
The exact undirected weighted algorithms (`mcb_sva_signed`, the trees and the binary search variants) need
`reduced_graph::simple`, where the self-loops are output directly as cycles and parallel edges are subdivided. In both
modes the algorithm only sees positive weights. Negative, infinite and NaN weights throw `std::invalid_argument`.
The cycles of weight zero are output first, the order of the others is the one of the algorithm.

### Running the MPI algorithms

The MPI algorithms use TBB threads inside every process. Open MPI can bind every process to a single core by default,
which leaves all the threads of a process on that core. Check with `--report-bindings`. Start
the processes without binding, or with as many cores per process as you want threads, for example

```
mpirun --bind-to none -np 4 mcb-dimacs-mpi -I graph.gr
mpirun --map-by ppr:1:node:pe=8 -np 4 mcb-dimacs-mpi -I graph.gr
```

The tests of the MPI algorithms are programs for `mpirun`, which `ctest` starts with 1, 2, 3, 4 and 7 processes.

## Binary search over the isometric cycles

The algorithms of this section are the randomized algorithms of Amaldi, Iuliano, Jurkiewicz, Mehlhorn and Rizzi,
*Improved minimum cycle bases algorithms by restriction to isometric cycles* (ESA 2009 and the journal version).
They compute the isometric cycles, sort them by weight, and put a binary tree on top of them, which keeps random
linear combinations of the cycles below the left child of every node. The shortest cycle which is not orthogonal to
a support vector is found by descending the tree, instead of scanning the candidate cycles or updating trees.

```cpp
// undirected graphs, over GF(2)
double w = parmcb::mcb_sva_iso_binary_search(g, weight_map, std::back_inserter(cycles), error, seed);
// directed graphs, modulo random primes, with loops and multiple edges allowed
double w = parmcb::mcb_sva_directed_iso_binary_search(g, weight_map, std::back_inserter(cycles), error, seed);
```

There are also `_tbb` versions, and for undirected graphs `mcb_sva_iso_binary_search_certified`, which outputs the
certificate of the section below. The result is always a cycle basis, and it is a minimum one with probability at
least $1-\mathit{error}$; a wrong result is heavier than the minimum. Checking the certificate with
`is_minimum_cycle_basis` turns the algorithm into one which never returns a wrong answer, as the check is
deterministic: repeat with another seed if it rejects.

* Undirected graphs need no loops and no multiple edges, as the other algorithms with trees.
* Directed graphs: every edge which is not the lightest between its two vertices, and every loop, is replaced by a
  path of two or three edges inside the algorithm. A run works modulo a random prime of size $O(m \log n)$ and fails
  with probability at most $1/8$. Every run gives a cycle basis, hence the lightest of $\lceil \log(\mathit{error}) / \log(1/8) \rceil$ runs
  is returned, instead of the majority vote of the paper. The cycle space must have fewer than about $10^7$ dimensions.
* `block_size` is the number of cycles at the bottom of the tree which are tested one by one, and `combinations`
  the number of random combinations per node, chosen from `error` if it is zero. They only change the speed and
  the probability of an error.
* The phase `combinations` and the counters `bs_decisions` and `bs_fallbacks` are in the measurements. A fallback
  is a search which went wrong and was noticed, and was repeated by a linear scan.
* The demo `mcb-dimacs` has the option `--isobinarysearch` (with `--signed=false`), and `mcb-directed-dimacs` has
  `--isobinarysearch`. Both have `--error`, `--seed` and `--combinations`.
* MPI versions are in `<parmcb/mpi/parmcb.hpp>`, and are called by all the processes with the same graph:
  `mcb_sva_iso_binary_search_mpi`, `mcb_sva_iso_binary_search_certified_mpi` and
  `mcb_sva_directed_iso_binary_search_mpi`, with `_tbb_` versions which also use the threads of every process. The
  cycles (and the certificate) are output at the process of rank 0, and all the processes return the weight. The
  shortest path trees are divided among the processes in blocks of consecutive vertices, and the processes share the
  table of the first vertex of all the shortest paths, which is $n^2$ numbers per process. The graph must be small
  enough for this. The process of rank 0 does the rest of the undirected algorithm. The directed runs, which are independent, are divided among all the processes. With the same seed the
  result is exactly the one of the sequential algorithm, whatever the number of processes, and the seed of the
  process of rank 0 is the one which is used. The demos are `mcb-dimacs-mpi` with the same options and
  `mcb-directed-dimacs-mpi`.

### Approximation algorithms with the binary search, and with MPI

The binary search over the isometric cycles can be the exact algorithm for the spanner of the approximation
algorithms: `approx_mcb_sva_iso_binary_search` for undirected graphs, and `approx_mcb_sva_directed_iso_binary_search`
for directed ones, both with `_tbb` versions. They have the parameters `error`, `seed`, `block_size` and
`combinations` of the binary search.

All the approximation algorithms have MPI versions in `<parmcb/mpi/parmcb.hpp>`, which all the processes call with the
same graph and parameters: `approx_mcb_sva_signed_tbb_mpi`, `approx_mcb_sva_fvs_trees_mpi`,
`approx_mcb_sva_iso_trees_mpi`, `approx_mcb_sva_iso_binary_search_mpi` and the directed
`approx_mcb_sva_directed_iso_binary_search_mpi`, with `_tbb_` versions of them which also use threads. The
processes build the same spanner, compute its minimum cycle basis together with the MPI algorithm of the name, and
divide the cycles of the edges which are not in the spanner among them. The cycles are output at the process of
rank 0, in the order of the sequential algorithm, and all the processes return the weight, which is the one of the
sequential algorithm. With the binary search the cycles are also the same as the ones of the sequential algorithm
with the same seed. The cycles of the undirected algorithms are the same sets of edges, but the order of the edges
inside a cycle is the one of a set of edges of the spanner, which depends on the memory. The demos `mcb-dimacs-mpi`
and `mcb-directed-dimacs-mpi` have the option `--k`.

### A 2-approximation with landmarks

`approx2_mcb_sva_landmark_trees` and `approx2_mcb_sva_landmark_trees_tbb` implement the 2-approximation algorithm
of Section 4 of

> T. Kavitha, K. Mehlhorn, D. Michail. New approximation algorithms for minimum cycle bases of graphs.
> Algorithmica 59(4):471-488, 2011.

for undirected graphs. They return a cycle basis of weight at most twice the minimum, for any weights. The collection
of candidate cycles has the cycles of every edge with a small set of landmark vertices, and the cycles of every edge
which touches the bunch of a vertex, which are the vertices closer to it than any landmark. The basis is then chosen
among them with the support vector algorithm, as for the other tree algorithms.

* The weight guarantee is deterministic and holds for any landmarks. The landmarks, which are chosen at random with
  the sample of Thorup and Zwick from the paper, only change the number of candidate cycles, and with it the running
  time. The parameter `landmarks` chooses that number instead, uniformly at random. The `seed` makes the choice
  repeatable, and the parallel version gives the same cycles as the sequential one with the same parameters.
* The cycles of a landmark include the ones whose two shortest paths start with the same edge, which are the cycles
  of closed walks through the last vertex which the paths share. They are needed for the collection to contain a
  basis, and they are the only candidates which are not simple cycles of the tree.
* The graph must have no loops and no multiple edges, as the other algorithms with trees.
* The demo `mcb-dimacs` has the options `--landmarktrees`, `--landmarks` and `--seed`.
* MPI versions `approx2_mcb_sva_landmark_trees_mpi` and `approx2_mcb_sva_landmark_trees_tbb_mpi` are in
  `<parmcb/mpi/parmcb.hpp>`, and are called by all the processes with the same graph. The process of rank 0 chooses the
  landmarks, with its seed, and builds the collection, which is divided among the processes, and every process cuts
  its trees to the paths of its cycles. The cycles are output at the process of rank 0, and all the processes return
  the weight. The basis may differ from the sequential one among cycles of the same weight. The demo `mcb-dimacs-mpi`
  has the same options.

## Certificates of optimality

The algorithms for undirected graphs which use the support vector approach can output a certificate that the basis has
minimum weight. For every cycle of the basis the certificate has the support vector which was used for finding it, as
a `std::list` of the edges with coefficient one. It is output with an additional output iterator.

```cpp
std::vector<std::list<Edge>> cycles, certificate;
double weight = parmcb::mcb_sva_signed_certified(g, weight_map, std::back_inserter(cycles),
        std::back_inserter(certificate));

auto result = parmcb::check_minimum_cycle_basis(g, weight_map, cycles, certificate);
if (!result.valid) std::cerr << result.reason << std::endl;
```

The functions are `mcb_sva_signed_certified`, `mcb_sva_signed_tbb_certified`, `mcb_sva_fvs_trees_certified`,
`mcb_sva_iso_trees_certified`, `mcb_sva_horton_trees_certified`, the `_tbb` versions of the last three, and the
`_certified_mpi` versions, which output the cycles and the certificate on the process with rank 0. The algorithms
which do not ask for a certificate are not changed, the certificate is made only
when its output iterator is not `parmcb::detail::NoCertificate`, which is decided at compile time.

`check_minimum_cycle_basis` does not use any code of the algorithms. It checks that the cycles are a basis, that the
intersections of the cycles with the vectors of the certificate are triangular with ones on the diagonal, and that no
cycle with an odd intersection with the vector of a cycle is lighter than that cycle. The last check is done with
plain searches on the graph with two copies of each vertex, and it is parallel if TBB is available. The explanation
that these conditions prove the minimality is in `verify_minimum.hpp`. The graphs must not have multiple edges or
loops, as in the algorithms, and the weights must not be negative.

## Measurements for experiments

The library can record how long the parts of an algorithm take, and how many operations they do. This is meant for
experiments, so it is **off by default**: without it every measurement point expands to nothing, and the compiled
code is the same as the one of a build which does not have them. To enable it configure with

```
cmake -DCMAKE_BUILD_TYPE=Release -DPARMCB_PROFILING=ON ..
```

The demos then have the option `--profile FILE`, which writes a JSON file. With `mcb-dimacs-mpi` every process writes
its own file, with the rank as a suffix, for example `FILE.rank3`. In your own code

```
parmcb::profile::reset();
parmcb::profile::set_info("graph", "w600.gr");
parmcb::mcb_sva_iso_trees(g, weight_map, out);
parmcb::profile::write("run.json");
```

The file has the following parts.

* `phases`: the wall clock seconds and the number of calls of `total`, `index`, `setup` (the shortest path trees and the
  candidate cycles, or the search graph), `heuristic` (the choice of the support vector), `search`, `support_update`,
  `output`, and for MPI `mpi_scatter`, `mpi_broadcast` and `mpi_reduce`. For the algorithms with trees `search` contains
  `parity_update` and `candidate_scan`. A phase is timed by the thread which runs the main loop, so with threads it is
  the elapsed time and not the sum of the times of the threads. The phases do not overlap, except for the ones inside
  `search`, and `total`, which contains all of them. The randomized directed algorithms repeat the main loop, and the
  times of all the repetitions are added up. The approximation algorithms have `spanner_build` (the construction of the
  spanner), `spanner_exact` (the exact algorithm on the spanner) and `spanner_extend` (the cycles of the edges which are
  not in the spanner), and `approx_total` which contains the last two but not the construction of the spanner, which
  is done before. The phases of the exact algorithm, as `total`, are then the ones of the run on the spanner.
* `counters`: operations which do not depend on the machine, for example `arcs_scanned`, `queue_pushes`,
  `trees_built` and `candidates_scanned`. The approximation algorithms count `spanner_edges`, `non_spanner_edges`,
  `hop_checks` (the bounded searches which decide if an edge is in the spanner) and `extend_searches`. With threads the numbers of a search which stops early can differ between
  runs, because the threads share the best weight found so far.
* `iteration_seconds`: for every iteration of the main loop, the seconds of every phase, with the names of the columns
  in `iteration_columns`. Use `write(file, false)` to leave it out of a large run.
* `environment`: what is needed to repeat the experiment, namely the compiler and its flags, the git commit and whether
  the working tree had changes, the number of threads of TBB, the number of processors which the process is allowed
  to use (an MPI launcher which binds the process to a core shows up here), the host and the time.
* `info`: the command line, the graph, and whatever you set with `set_info`.

The measurement points are not inside the innermost loops: the searches add to local
variables, which are added to the counters once when the search ends.

## Examples

See [examples/README](examples/README.md) for complete programs which show the sequential, parallel (TBB), unweighted,
directed, approximation, randomized, certified, MPI and profiling algorithms, and how to read a graph from a file. They
are built and run by `ctest` with the rest of the library (`-DPARMCB_BUILD_EXAMPLES=OFF` turns them off).

## Develop

In order to build the library you need to have CMake installed. A C++-14 compiler is required, such as 
GCC or Clang.

### Using Eclipse

Assume the source file is downloaded in a folder called `parmcb`. Create a folder called `parmcb-build`
parallel to the `parmcb` folder. This works best when using Eclipse. 

Switch to your new folder `parmcb-build` and issue 

```
cmake ../parmcb/ -G"Eclipse CDT4 - Unix Makefiles" -DCMAKE_BUILD_TYPE=Release
```

in order to build without debugging symbols. Use Debug if debugging symbols are required.
Open up Eclipse and import an existing project into the workspace.

### Using Clang

Use 

```
CC=/usr/bin/clang CXX=/usr/bin/clang++ cmake ../parmcb/ -G"Eclipse CDT4 - Unix Makefiles" -DCMAKE_BUILD_TYPE=Release
```

### Custom TBB location 

See the following [guide](https://software.intel.com/en-us/articles/installing-intel-free-libs-and-python-apt-repo) 
on how to install TBB in Ubuntu based systems.

If cmake fails to locate TBB, try something like 

```
TBBROOT=/apps/compilers/intel/19.0.1/tbb cmake ../parmcb/
```

or 

```
TBBROOT=/opt/intel/oneapi/tbb/latest cmake ../parmcb/ -G"Eclipse CDT4 - Unix Makefiles" -DCMAKE_BUILD_TYPE=Release
```

### Logging

The library has some log statements at various locations that can be helpful. To compile with these statements 
use the parameter `PARMCB_LOGGING` as shown in the following:

```
cmake ../parmcb/ -G"Eclipse CDT4 - Unix Makefiles" -DCMAKE_BUILD_TYPE=Debug -DPARMCB_LOGGING=ON
```

### Linker errors

If you are experiencing any linker errors with the boost libraries, then you boost libraries
might have been compiled with an older ABI. In that case a possible workaround is to use 

```
add_definitions(-D_GLIBCXX_USE_CXX11_ABI=0)
```

in the `CMakeLists.txt` file.

Happy coding!

## License 

The library may be used under the terms of the [Boost Software License, Version 1.0](https://www.boost.org/LICENSE_1_0.txt). 
Please note that the library is distributed WITHOUT ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
FITNESS FOR A PARTICULAR PURPOSE.

Please refer to the license for details.

SPDX-License-Identifier: BSL-1.0

## Author

(C) Copyright 2019-2026, by Dimitrios Michail



