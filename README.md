# Galois conjugation and uniqueness of minimum adjacency gaps

Nicholas Perry · [ORCID 0009-0006-4412-4445](https://orcid.org/0009-0006-4412-4445) · Independent researcher, Council Bluffs, Iowa

28 December 2026 · Research draft for independent review · Archive [doi:10.5281/zenodo.25678803](https://doi.org/10.5281/zenodo.25678803) (all versions)

The manuscript develops two criteria for differences of algebraic
numbers. The first controls the graph formed by the Galois translates of
a pair of squares. The second detects ordered stabilizers by signs.

[Read the paper (PDF)](galois-spectral-gaps.pdf) · [LaTeX source](galois-spectral-gaps.tex) · [Arithmetic checks](paper_check.py) · [Tests of Theorem 2.1](checks/theorem-2-1)

## Prior work

The structural theorems are due to Cai, Chen and Zhang (trees) and to
Liu, Tait and Wang (connected graphs), answering conjectures of
Jovović, Koledin and Stanić and of Stanić; Cai, Chen and Zhang raised the
question of the optimal parameter. The reconstruction step rests on
Whitney's line-graph theorem, and its second proof uses the signed
line-graph conventions of Zaslavsky and Stanić. Differences of conjugates
and of Pisot numbers were studied by Dubickas and Smyth, Dubickas,
Dubickas, Hare and Jankauskas, and Bertin and Zaïmi. The double-comet case
extends the author's [double-comet note](https://doi.org/10.5281/zenodo.25137792).
No equivalent of the reconstruction theorem was located; priority is
provisional, since Dubickas (2024) was read only through its abstract and
the author's conference summary of its results.

## Results

- **Double comets.** For every order of at least 200, the minimizing
  number of leaves per hub is unique. The gaps are pairwise distinct
  throughout the interval containing all candidates.
- **Uniform rounding (Theorem 4.5).** Every adjacent comparison in that
  interval has the sign of $S_q(A)-1$. The [selector](optimal_leaves.py)
  finds the minimizing leaf count by binary search using only integers.
- **Double kites.** At fixed order, clique sizes of at least seven
  give pairwise distinct gaps. The minimizing clique size within the
  family is unique for every order of at least 100.
- **Structural implications.** Earlier structural results yield uniqueness
  among trees from order 200 and among connected graphs for all
  sufficiently large orders. The latter threshold remains unspecified.

- **Reconstruction from a difference (Theorem 2.1).** Under explicit
  separation hypotheses, the orbit graph of the squares is determined up
  to isomorphism, except that a matching can correspond to a union of
  three-vertex paths.
- **Signs of incidence (Lemma 2.4, Theorem 2.6).** The conjugates of the
  difference determine the incidence signs of the orbit graph. A product
  of three signs separates Whitney's triangle from the claw, and the
  reconstruction is Galois-equivariant whenever the orbit graph is not a
  matching. Example 2.7 shows that an equivariant choice can fail for a
  single edge.

## Uniform rounding

For $n\ge 200$, set $q=k-1$, where $k$ is the number of leaves per hub,
and $A=n-2q-4$. On $17\le q<\lfloor n/4\rfloor-2$, increasing $q$ by one
decreases the gap exactly when

$$
q^{A+10}(q+2)^2 < (q+1)^{A+6}(q-1)^4.
$$

The proof on pages 13–15 uses cancellation between the two reflection
modes and a determinant of consecutive Padé approximants. It gives a
second proof that adjacent gaps cannot tie. The original conjugation
proof of uniqueness retains the 17 thresholds. Corollary 4.4 also
distinguishes nonadjacent candidates.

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

The last command prints 25, the number of leaves per hub. The selector
accepts a single integer order of at least 200. It uses $O(\log n)$
comparisons with integers of up to $O(n\log n)$ bits each.

- The fixed checks cover the two endpoint identities by polynomial
  interpolation, numerical constants in the estimates, the 17 adjacent
  thresholds and the diameter comparisons for double kites.
- The uniform rounding checks verify the error and separation constants
  with rational arithmetic. They also test the Padé remainder and
  determinant identities coefficient by coefficient at eight even and
  odd exponents.
- The last check in paper_check.py verifies the separate full-interval
  corollary. It tests two integer inequalities for each of 2,890 pairs
  of bases, independently of graph order. The main uniqueness proof
  does not use this extension.
- [Selector tests](test_selector.py) use tridiagonal inertia only as an
  independent check. They cover both ends of the interval at order 200
  and both sides of the switches at orders 209/210, 306/307 and 317/318.
  The order 199 example exercises only the test routine.
- The programs check finite arithmetic and implementation behavior.
  The analytic estimates and Galois arguments are proved in the paper.
  The all-tree and all-connected-graph conclusions invoke two structural
  theorems cited there. The explicit threshold 100 applies within the
  double-kite family.

## Tests of Theorem 2.1

The folder [checks/theorem-2-1](checks/theorem-2-1) holds independent
finite tests at B = 1. They need Python 3.9+ and g++ with C++17.

```sh
cd checks/theorem-2-1
python3 run.py
python3 -I quadratic_examples.py
```

The first command runs 1,975,798 exact comparisons of distinct admissible
pairs with equal gaps in five real biquadratic fields, a cyclic cubic field
and a dihedral quartic field. It includes 17,301 comparisons with nonreal
conjugates of the gap and 15,832 instances of case (b), tests the
incidence-sign identity on every pair of distinct incident edges in the
real fields, and found no failure. Its output matches
[results.txt](checks/theorem-2-1/results.txt). The second command checks
Examples 2.2 and 2.7 exactly. These are finite tests; the proofs are in
the paper.

## License

The paper is released under
[CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). See
[CITATION.cff](CITATION.cff) for the citation.

The selector and tests are adapted from the earlier
[double-comet uniqueness note](https://github.com/luckyseoul/double-comet/tree/003a858e454513c206a304aff196cc8c02254224/uniqueness/analytic).
AI assistance was used for mathematical development, drafting and verification.
