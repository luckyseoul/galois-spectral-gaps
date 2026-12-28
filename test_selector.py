"""Compare the integer selector with independent dyadic inertia certificates."""
from fractions import Fraction
from importlib.util import module_from_spec, spec_from_file_location
from math import isqrt
from pathlib import Path
import unittest

HERE = Path(__file__).resolve().parent
spec = spec_from_file_location("optimal_leaves", HERE / "optimal_leaves.py")
selector = module_from_spec(spec)
spec.loader.exec_module(selector)


def above(n, q, a, b):
    """Count eigenvalues above a nonintegral a/b > 2 in the compressed path."""
    if a <= 2*b or a % b == 0:
        raise ArithmeticError("probe must be nonintegral and above two")
    # Leading determinants of b*(a/b I - adjacency), D_0=1, D_1=a.
    # A zero determinant would make a/b an algebraic integer.
    prev, cur, changes = 1, a, 0
    ell = n-2*q-2
    for edge in range(ell+1):
        w2 = q+1 if edge in (0, ell) else 1
        prev, cur = cur, a*cur - b*b*w2*prev
        if not cur:
            raise ArithmeticError("zero pivot")
        changes += (prev < 0) != (cur < 0)
    return changes


def gap_bounds(n, q, bits=None):
    """Certify strict gap bounds for a test case by four determinant counts."""
    scale = q**(n-2*q-4)
    if bits is None:
        bits = scale.bit_length()//2 + 21
    b = 1 << bits
    # F(q) and L_n(q)/2 only suggest where to probe. The counts certify
    # both root intervals independently of the accuracy of these guesses.
    center = isqrt((q+1)**2 * b*b // q)
    half = isqrt((b*(q-1)*(q*q-1))**2 // (4*q**6*scale))
    radius = 12
    probes = (center-half-radius, center-half+radius,
              center+half-radius, center+half+radius)
    if half <= radius or [above(n, q, a, b) for a in probes] != [2, 1, 1, 0]:
        raise ArithmeticError("failed to certify the two root intervals")
    return Fraction(probes[2]-probes[1], b), Fraction(probes[3]-probes[0], b)


def inertia_step(n, q):
    lo, hi = gap_bounds(n, q)
    low, high = gap_bounds(n, q+1)
    if low >= hi:
        return 1
    if high <= lo:
        return -1
    raise ArithmeticError("gap intervals overlap")


class SelectorTests(unittest.TestCase):
    def test_domain(self):
        for n in (199, 200.5):
            with self.assertRaises(ValueError):
                selector.optimal_leaves(n)
        for n, q in ((199, 23), (200, 16), (200, 48), (200, 24.5)):
            with self.assertRaises(ValueError):
                selector.exact_step(n, q)

    def test_interval_ends(self):
        # First and last adjacent pairs at the smallest permitted order.
        for q in (17, 47):
            with self.subTest(q=q):
                self.assertEqual(selector.exact_step(200, q), inertia_step(200, q))

    def test_switches(self):
        # Consecutive orders straddling three changes in the optimum.
        for q, n0 in ((24, 209), (33, 306), (34, 317)):
            for n, sign, leaves in ((n0, 1, q+1), (n0+1, -1, q+2)):
                with self.subTest(n=n, q=q):
                    self.assertEqual(inertia_step(n, q), sign)
                    self.assertEqual(selector.exact_step(n, q), sign)
                    self.assertEqual(selector.optimal_leaves(n), leaves)

    def test_odd_path(self):
        # Exercise inertia below 200 only on a previously certified pair.
        self.assertEqual(inertia_step(199, 23), 1)

    def test_ratio(self):
        # Exact ratio bounds from the n=200 row of uniqueness/winners.csv.
        self.assertEqual(selector.optimal_leaves(200), 25)
        lo, hi = gap_bounds(200, 24, 430)
        runner_lo, runner_hi = gap_bounds(200, 23, 430)
        self.assertGreater(lo, 0)
        self.assertLess(Fraction(7149800435, 7065429949), runner_lo / hi)
        self.assertLess(runner_lo / hi, runner_hi / lo)
        self.assertLess(runner_hi / lo, Fraction(436137826537, 430991226887))


if __name__ == "__main__":
    unittest.main()
