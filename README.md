# Hanoi graph metric dimension

General exact and verification code for the metric dimension of the `p`-peg Hanoi graph `H_p^n`.

The repository accompanies the note

> El-Mehdi Mehiri, *A Counterexample to a Conjecture of Hinz and Movarraei on the Metric Dimension of Hanoi Graphs*.

The code is **not restricted to `H_6^3`**. The numbers of pegs and discs are command-line parameters.

## What the program does

For arbitrary `p >= 3` and `n >= 1`, the program can:

1. construct `H_p^n` directly from the legal Tower of Hanoi moves;
2. compute all-pairs shortest-path distances by breadth-first search;
3. verify any user-supplied resolving set;
4. exactly test whether a resolving set of size **at most** `k` exists;
5. exploit the automorphisms induced by permutations of the peg labels;
6. reproduce the exact `H_6^3` computation used in the accompanying note.

The exact search is exponential, so arbitrary large instances are not expected to be practical. The graph and distance routines are general, while the feasibility of an exact metric-dimension calculation depends strongly on `p`, `n`, and `k`.

## Compile

A C++17 compiler is sufficient. OpenMP is optional.

### Parallel build (recommended)

```bash
g++ -O3 -std=c++17 -fopenmp hanoi_metric.cpp -o hanoi_metric
```

or simply

```bash
make
```

### Serial build

```bash
g++ -O3 -std=c++17 hanoi_metric.cpp -o hanoi_metric
```

or

```bash
make serial
```

## General usage

```text
./hanoi_metric --pegs P --discs N [action] [options]
```

### Verify a candidate resolving set

For `H_6^3`:

```bash
./hanoi_metric --pegs 6 --discs 3 \
  --check-set 252,303,144,555,010,233,100
```

The expected conclusion is

```text
Candidate set {252,303,144,555,010,233,100} IS a resolving set for H_6^3.
Therefore mu(H_6^3) <= 7.
```

### Exact search for a lower bound

To decide exactly whether `H_6^3` has a resolving set of size at most `6`:

```bash
./hanoi_metric --pegs 6 --discs 3 --exact-k 6
```

If no such set exists, the program certifies

```text
mu(H_6^3) >= 7.
```

The same syntax applies to other parameters, for example

```bash
./hanoi_metric --pegs 7 --discs 3 --exact-k 7
```

but exact-search time can grow very rapidly.

## Reproduce the paper computation

The convenience command

```bash
./hanoi_metric --paper-h63
```

performs both parts of the computer-assisted proof:

* verifies that

  ```text
  {252,303,144,555,010,233,100}
  ```

  resolves `H_6^3`;
* exhaustively excludes every resolving set of size `6`.

A successful run ends with

```text
Upper bound verified: {252,303,144,555,010,233,100} resolves H_6^3.
Symmetry reduction verified: 52 canonical same-pattern cases checked.
Lower bound verified: no resolving set of size 6 exists.
Conclusion: mu(H_6^3) = 7.
```

Equivalently:

```bash
make paper
```

## Symmetry reduction

Permuting the `p` peg labels gives automorphisms of `H_p^n` and preserves all graph distances.

The program uses two exact pair reductions.

### Same-equality-pattern reduction

A vertex word has an equality pattern obtained by forgetting the actual peg labels and retaining only which positions are equal. For `n=3`, these are

```text
aaa, aab, aba, abb, abc.
```

If `k` is larger than the number of possible equality patterns, every `k`-element set contains two vertices with the same pattern. The program then fixes such a pair canonically under peg permutations and searches for the remaining `k-2` landmarks.

For `H_6^3` and `k=6`, this produces exactly the orbit counts used in the note:

```text
1 + 6 + 6 + 6 + 33 = 52.
```

This reduction is selected automatically whenever the pigeonhole condition is valid.

### All-pair orbit reduction

If the pigeonhole condition is not available, the program can instead enumerate all orbits of unordered vertex pairs under simultaneous peg relabelling. This is also exact and works for arbitrary `p` and `n`, although it usually gives more canonical cases.

Select a mode explicitly with

```bash
--pair-mode auto
--pair-mode same
--pair-mode all
```

`auto` is the default.

## Exact completion search

For a fixed canonical pair `{a,b}`, let `U_{a,b}` be the unordered vertex pairs not distinguished by `a` and `b`. For every remaining landmark `r`, the program stores

```text
E_r = {{u,v} in U_{a,b} : d(u,r) = d(v,r)}.
```

A completion resolves the graph exactly when the intersection of the corresponding `E_r` sets is empty.

The sets are represented as bitsets. When four landmarks remain, the program uses the meet-in-the-middle search from the paper: it builds intersections `E_c intersect E_d` and tests disjoint pairs of such intersections. A generic recursive exhaustive search is available for other completion sizes or when the pair table would be too large.

## Vertex notation

For `p <= 10`, vertices use the standard Hanoi word notation `s_n ... s_1`, for example `252`.

For `p > 10`, use bracketed comma-separated peg labels, for example

```text
[0,11,2]
```

and separate vertices in a set with semicolons.

## Useful options

Suppress diagnostics:

```bash
./hanoi_metric --pegs 6 --discs 3 --exact-k 6 --quiet
```

Run only one canonical pair case:

```bash
./hanoi_metric --pegs 6 --discs 3 --exact-k 6 --case 0
```

Show help:

```bash
./hanoi_metric --help
```

## Reproducibility

The graph is generated from scratch; no precomputed graph, distance matrix, or orbit data are stored. The exact lower-bound search is exhaustive rather than heuristic and does not require a commercial MIP/ILP solver.

For the accompanying paper, the command to cite/reproduce is simply

```bash
./hanoi_metric --paper-h63
```

## Citation

If you use this software, please cite the accompanying mathematical note. Citation metadata are also provided in `CITATION.cff`.

## License

MIT License. See `LICENSE`.
