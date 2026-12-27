# Independent tests of Theorem 2.1

These checks accompany the 27 December 2026 audit of [the theorem at 7fbd358](https://github.com/luckyseoul/galois-spectral-gaps/blob/7fbd358e748b5836472181f153d6be42dcc5ccae/galois-spectral-gaps.tex#L110-L226). They are independent of the graph census and of the original verification scripts.

## Run

Unpack the directory. Use Python 3.9 or newer and g++ with C++17 and 128-bit integers. No external Python dependencies or data are needed. Keep assertions enabled.

```sh
python3 run.py
```

The driver certifies the cubic interval endpoints with integers, compiles the real field tests inside a temporary directory, runs all eight boxes and checks totals. The reference run is in results.txt. An inconclusive interval sign aborts the run. A square-root approximation in the real field test only initializes the exact integer floor calculation.

## Scope

In each box the bound B is one. Test ordered real pairs x > y > 3 where each element is an integer linear combination of the basis listed below divided by r. Each coefficient ranges from −T through T inclusive. Each unordered comparison of distinct pairs sharing a gap is tested once within its box, ordered by increasing x. No cross-box comparisons or deduplication are performed.

| Field and basis | Parameters |
|---|---|
| Real biquadratic fields with basis 1, √p, √q, √(pq) | (p,q,r,T) = (10,17,3,27), (2,3,2,19), (2,5,3,19), (3,7,4,19), (5,13,5,19) |
| Real cyclic cubic with basis 1, t, t² where t > 1 and t³ + t² − 2t − 1 = 0 | (r,T) = (2,30), (3,30) |
| Real subfield of the dihedral splitting field of z⁴ − 2, with basis 1, t, t², t³ for t = 2^(1/4) | (r,T) = (2,10) |

For each x, a second distinct absolute value above one among its conjugates forces the choice of y under hypothesis (ii). If x has no second absolute outlier, then y cannot have one either. Otherwise a conjugate of y would be ±x and the inverse action would give a second outlier for x. A nonreal outlier disqualifies the pair.

The scripts group by exact coefficient vectors, compare with rational intervals and use the relative automorphism for every ordered pair of translates. Graph vertices in real fields are encoded by absolute values since equality of squares is equivalent there. The dihedral test uses actual complex squares as vertices and squared moduli only for numerical bounds. In the equal-size branch the multiset of vertex incidence sets certifies an isomorphism respecting the prescribed edge map. In the split branch the test checks that the smaller graph is a matching and that each larger edge meets exactly one other edge, with twice as many edges.

The supplemental check for distinct incident edges multiplies the signs of real parts of the two relative gap images. The result must equal +1 if the common endpoint bears the same mark on both edges and −1 if the marks differ. The mark is +1 for the x endpoint and −1 for the y endpoint using the chosen automorphism.

## Quadratic examples

`quadratic_examples.py` checks Example 2.2 (case (b) in Q(√17)) and Example 2.7 (an isolated edge in Q(√101) with no equivariant vertex bijection) in exact rational arithmetic.

```sh
python3 -I quadratic_examples.py
```

## Counts

The 1,975,798 comparisons include 15,832 cases of the allowed split. These are finite checks. They cannot certify the theorem in all fields or establish originality.
