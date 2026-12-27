# Galois conjugation and uniqueness of minimum adjacency gaps

Nicholas Perry, 26 December 2026. Research draft for independent review.

The manuscript develops two criteria for differences of algebraic
numbers. The first controls the graph formed by the Galois translates of
a pair of squares. The second detects ordered stabilizers by signs.

[Read the paper (PDF)](galois-spectral-gaps.pdf) · [LaTeX source](galois-spectral-gaps.tex) · [Arithmetic checks](paper_check.py)

## Results

- **Double comets.** For every order of at least 200, the minimizing
  number of leaves per hub is unique. The gaps are pairwise distinct
  throughout the interval containing all candidates.
- **Double kites.** At fixed order, clique sizes of at least seven
  give pairwise distinct gaps. The minimizing clique size within the
  family is unique for every order of at least 100.
- **Structural implications.** Earlier structural results yield uniqueness
  among trees from order 200 and among connected graphs for all
  sufficiently large orders. The latter threshold remains unspecified.

## Build the paper

Run these commands from the repository root. A TeX Live distribution with the recommended LaTeX packages,
Latin Modern, TikZ, titlesec, enumitem and microtype is sufficient. The
figures and references are included in the LaTeX file.

```sh
pdflatex -interaction=nonstopmode -halt-on-error galois-spectral-gaps.tex
pdflatex -interaction=nonstopmode -halt-on-error galois-spectral-gaps.tex
```

## Verify the arithmetic

The programs use the Python 3.9+ standard library and no external data.

```sh
python3 -I -O paper_check.py
python3 -I test_selector.py -v
python3 -I optimal_leaves.py 200
```

The last command prints 25, the number of leaves per hub. The public
selector accepts a single integer order of at least 200. It compares
rational powers and uses integer tridiagonal inertia if a comparison is
too close to decide from the error estimate. Runtime and memory can
grow substantially with the order.

- The fixed checks cover the two endpoint identities by polynomial
  interpolation, numerical constants in the estimates, the 17 adjacent
  thresholds and the diameter comparisons for double kites.
- The last check in paper_check.py verifies the separate full-interval
  corollary. It tests two integer inequalities for each of 2,890 pairs
  of bases, independently of graph order. The main uniqueness proof
  does not use this extension.
- The five selector tests use existing examples at orders 199 and 200.
  The test at 199 exercises only the low-level inertia routine. Two
  tests of neighboring steps deliberately force the fallback branch
  while retaining the actual arithmetic. No graph census is run.
- The programs check finite arithmetic and implementation behavior.
  The analytic estimates and Galois arguments are proved in the paper.
  The all-tree and all-connected-graph conclusions invoke two structural
  theorems cited there. The explicit threshold 100 applies within the
  double-kite family.

The selector and tests are adapted from the earlier
[double-comet note](https://github.com/luckyseoul/double-comet/tree/003a858e454513c206a304aff196cc8c02254224/uniqueness/analytic).
AI assistance was used for mathematical development, drafting and verification.
