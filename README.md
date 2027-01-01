# Galois conjugation and uniqueness of minimum adjacency gaps

Nicholas Perry · [ORCID 0009-0006-4412-4445](https://orcid.org/0009-0006-4412-4445) · Independent researcher, Council Bluffs, Iowa

31 December 2026 · Research draft for independent review · Archive [doi:10.5281/zenodo.25678803](https://doi.org/10.5281/zenodo.25678803) (all versions)

**Revision draft.** Theorem 1.2 separates all double-kite gaps at each
order $n\ge4$. Theorem 5.6 gives the exact clique-size selector.
The analytic proof on pages 24–31 is self-contained. The arithmetic
checks for Theorem 5.6 are optional.

**Version 2 results.** Theorem 4.5 gives an integer rule for selecting the minimizing
double comet for $n\ge 200$. Theorem 4.6 separates all nonpath double-comet
gaps at each order $n\ge 6$. Estimate (4.13) assumes $n\ge 28$. The proof
uses exact comparisons for orders 6–27.

The manuscript develops two criteria for differences of algebraic
numbers. The first controls the graph formed by the Galois translates of
a pair of squares. The second detects ordered stabilizers by signs.

[Read the paper (PDF)](galois-spectral-gaps.pdf) · [LaTeX source](galois-spectral-gaps.tex) · [Arithmetic checks](paper_check.py) · [Tests of Theorem 2.1](checks/theorem-2-1)

[Double-kite selector](optimal_clique.py) · [Selector checks](check_selector.py) · [Standalone proof](kite-selector.pdf)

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

- **Distinct double-comet gaps (Theorem 4.6).** At any fixed order
  $n\ge 6$, the adjacency gap determines the number of leaves per hub
  among all nonpath balanced double comets.
- **Uniqueness (Theorem 1.1).** For $n\ge 200$, the minimizing leaf
  count is unique over the entire double-comet family.
- **Uniform rounding (Theorem 4.5).** For $n\ge 200$, every adjacent
  comparison in the candidate interval has the sign of $S_q(A)-1$.
  The [selector](optimal_leaves.py)
  finds the minimizing leaf count by binary search using only integers.
- **Double kites.** At every order $n\ge4$ the gap determines the
  clique size over $2\le r\le\lfloor n/2\rfloor$. Section 5 uses one side
  of the signed test, normalized traces and a path comparison. The means
  for sizes 3 and 5 coincide when $12\mid n$, but the degrees of those
  gaps differ. For $n\ge100$ the earlier bound on the minimizing size
  ($r\ge7$) is retained as a separate corollary.
- **Double-kite selector (Theorem 5.6).** The gaps strictly decrease to
  the minimum and then strictly increase, allowing an empty side.
  [Binary search](optimal_clique.py) finds the minimizing size for every
  $n\ge4$ using integer arithmetic.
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

## Exact double-kite selector

Sections 5.6–5.11 of the [main paper](galois-spectral-gaps.pdf#page=24)
give the analytic proof of Theorem 5.6. The score in (5.5) approximates
twice the reciprocal gap. Both the paper and the [standalone proof](kite-selector.pdf)
use $d=n-2r+1$ for the distance between hubs. The code calls it `a`.

For $w=r-2\ge32$, the trace congruence leaves only $d\equiv8\pmod{12}$
as a possible source of cancellation. One-sided Taylor bounds exclude
near equality up to $w=59454$ and from $w=59455$ onward. For smaller bases,
the paper supplies rational estimates for 31 crossing exponents. The
hub equations settle the short paths and the triangle step. The proof
requires no interval certificate or numerical eigenvalue calculations.

For every integer $n\ge4$, [optimal_clique.py](optimal_clique.py) returns the
unique minimizing clique size $r$ for $\mathrm{DK}(r,n-2r)$. It uses
$O(\log n)$ adjacent comparisons, integer arithmetic and no eigenvalue
calculations. The program handles the path separately and reverses the
score comparison at $(n,r)=(10,3)$, where size 4 beats size 3.

```sh
python3 -I optimal_clique.py 22
python3 -I optimal_clique.py 325
python3 -I optimal_clique.py 1000000
```

The outputs are 5, 37 and 42862. In Python, call `optimal_clique(n)` or
`exact_step(n, r)`. The latter returns the sign of $g_n(r+1)-g_n(r)$.
A negative sign means the larger clique gives a smaller gap.

### Optional checks for Theorem 5.6

Run `python3 -I -O check_selector.py` from the repository root with Python
3.9 or later and the standard library. Compare the output with
[kite-selector-checks.txt](kite-selector-checks.txt). The script checks
the Taylor coefficients and endpoint inequalities, the logarithm bounds
at the two critical integers, all 31 crossover values and 19 hub
substitutions using rational arithmetic.

The independent regression tests retain seven path and 51 short nonpath
comparisons. Tridiagonal inertia checks every adjacent step through order 36
and both sides of the switches after orders 97, 206, 269, 302 and 324.
To rebuild the [standalone note](kite-selector.tex), run
`pdflatex -interaction=nonstopmode -halt-on-error kite-selector.tex` twice.

## Uniform rounding

For $n\ge 200$, set $q=k-1$, where $k$ is the number of leaves per hub,
and $A=n-2q-4$. On $17\le q<\lfloor n/4\rfloor-2$, increasing $q$ by one
decreases the gap exactly when

$$
q^{A+10}(q+2)^2 < (q+1)^{A+6}(q-1)^4.
$$

The proof in Section 4.5 uses cancellation between the two reflection
modes and a determinant of consecutive Padé approximants. It gives a
second proof that adjacent gaps cannot tie. The original conjugation
proof of uniqueness retains the 17 thresholds. Corollary 4.4 also
distinguishes nonadjacent candidates.

## Pairwise separation at every order

Theorem 4.6 extends Corollary 4.4 to every
$2\le k\le\lfloor(n-2)/2\rfloor$. The choices $k=0,1$ both describe
the path and are excluded. The proof uses two exact finite checks.

- For $n\ge 28$, estimates in terms of the distance between hubs and
  Galois conjugation leave 5,680 fixed pairs of bases. For each pair
  two rational inequalities certify the comparison for all allowed path
  lengths, with no upper bound on the order.
- For $6\le n\le 27$, integer determinant counts enclose 132 gaps
  and certify all 440 comparisons between graphs of the same order.

This separation result does not change the selector's domain or the
threshold for the structural result about trees.

## Build the paper

Run these commands from the repository root. A TeX Live distribution with the recommended LaTeX packages,
Latin Modern, TikZ, titlesec, enumitem and microtype is sufficient. The
figures and references are included in the LaTeX file.

```sh
pdflatex -interaction=nonstopmode -halt-on-error galois-spectral-gaps.tex
pdflatex -interaction=nonstopmode -halt-on-error galois-spectral-gaps.tex
```

## Verify the arithmetic

These commands use the Python 3.9+ standard library and no external data.

```sh
python3 -I -O paper_check.py
python3 -I -O check_selector.py
python3 -I test_selector.py -v
python3 -I optimal_leaves.py 200
```

The last command prints 25, the number of leaves per hub. The double-comet selector
accepts a single integer order of at least 200. It uses $O(\log n)$
comparisons with integers of up to $O(n\log n)$ bits each.

- The fixed checks cover the two endpoint identities by polynomial
  interpolation, numerical constants in the estimates, the 17 adjacent
  thresholds, the double-kite trace tables and path inequalities, and
  the two order-22 gap intervals at clique sizes 5 and 6.
- The uniform rounding checks verify the error and separation constants
  with rational arithmetic. They also test the Padé remainder and
  determinant identities coefficient by coefficient at eight even and
  odd exponents.
- Corollary 4.4 retains its separate check of 2,890 pairs of bases.
  The original uniqueness proof is independent of the subsequent
  separation results.
- Theorem 4.6 checks run by default. To inspect the certificates, run
  `python3 -I -O paper_check.py --details`. Rows of the form
  `switch q t j` give the switching exponent. In
  `gap n q lower upper denominator`, divide both endpoints by the
  denominator to get the open interval containing the gap.
- [Selector tests](test_selector.py) use tridiagonal inertia only as an
  independent check. They cover both ends of the interval at order 200
  and both sides of the switches at orders 209/210, 306/307 and 317/318.
  The order 199 example exercises only the test routine.
- The programs check finite arithmetic and implementation behavior.
  The analytic estimates and Galois arguments are proved in the paper.
  The all-tree and all-connected-graph conclusions invoke two structural
  theorems cited there.

## Independent double-kite check

With SymPy installed, run `python3 -I check_kite_blocks.py` to factor 48
reflection blocks over the rationals and check the deletions in Lemma 5.1.
The cases include every triangle residue modulo 12 and both order-22
examples. The gap means at clique sizes 5 and 6 are $1/4$ and $1/21$.
The proof in Section 5 works for unbounded order independently of these tests.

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

The double-comet selector and its tests are adapted from the earlier
[double-comet uniqueness note](https://github.com/luckyseoul/double-comet/tree/003a858e454513c206a304aff196cc8c02254224/uniqueness/analytic).
AI assistance was used for mathematical development, drafting and verification.
