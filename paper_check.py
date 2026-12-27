"""Fixed arithmetic for the double-comet and double-kite proofs, Python 3.9+.

Run python3 -I paper_check.py. No order or graph search is performed.
The analytic inequalities away from their starting points and the Galois
arguments are treated in the paper.
"""
from fractions import Fraction
from itertools import product


def check(condition, label):
    if not condition:
        raise ArithmeticError(label)


def comet():
    # At n=200 the comparator q=24 has exponent 74.  The short-path
    # comparison uses (n/8-1)^(3n/8-2) = 24^73 instead.
    check(24**74 > 201**2, "path comparison")
    check(24**74 > 32 * 16**82, "small q")
    check(24**73 > 32 * 50**50, "short path")
    check(200 * 4**2 > 9**3, "positive log term in short-path derivative")
    # log 3 > 2*(1/2 + (1/2)^3/3) = 13/12 > 3/(2 sqrt(2)).
    check(13**2 * 8 > 9 * 12**2, "coarse exponential bound")
    check(100**2 * 200**14 < 17**99, "squared log-error bound")
    check(8 * 10000 < 200**6, "selector tolerance below table margin")
    check(35**2 * 500**2 > 34 * 3001**2, "F(34) > 6 + 1/500")
    check(4 * 17**50 > 204**2, "in-band separation")

    # Substitute b(q)=(q-1)^2(q+1)/q^3 directly into the squared ratio.
    # S_q(j) = q^(j+10) (q+2)^2 / ((q+1)^(j+6) (q-1)^4).
    exponents = (101, 109, 116, 124, 132, 141, 149, 157, 166,
                 174, 183, 191, 200, 209, 218, 227, 236)
    check(len(exponents) == 17, "threshold count")
    for q, j in enumerate(exponents, 17):
        p = q**(j+10) * (q+2)**2
        d = (q+1)**(j+6) * (q-1)**4
        check(10000 * p > 10001 * d, f"S_{q}({j})")
        check(10000 * p * q < 9999 * d * (q+1), f"S_{q}({j+1})")
    print("PASS comet bounds and 34 threshold inequalities")


def full_interval():
    # Separation on the full candidate interval. No n enters this test.
    def coefficient(q):
        return Fraction((q-1)**2*(q+1), q**3)

    check(18**2 * 1000**2 > 17 * 4001**2, "F(17) > 4.001")
    check(34**2 * 1000**2 < 33 * 5999**2, "F(33) < 5.999")
    check(197**2 * 1000**2 > 196 * 14001**2, "F(196) > 14.001")
    count = 0
    for q in range(17, 34):
        for t in range(q + 1, 196):
            factor = (coefficient(t) / coefficient(q) * t**(t - q))**2
            p, d = factor.numerator, factor.denominator
            j = 0
            for i in reversed(range(14)):
                a = j + 2**i
                if p * q**a >= d * t**a:
                    j = a
            check(10000*p*q**j > 10001*d*t**j, f"lower {q}, {t}, {j}")
            check(10000*p*q**(j+1) < 9999*d*t**(j+1), f"upper {q}, {t}, {j}")
            count += 1
    check(count == 2890, "full-interval pair count")
    print("PASS 2,890 fixed base pairs (5,780 inequalities)")


def kite():
    # At n=100 compare the r=15 upper bound with both diameter bounds.
    check(13**70 > 100 * 99 * 5**98, "r <= 5 at n=100")
    check(13**70 > 100 * 99 * 6**90, "r = 6 at n=100")
    check(6 * 101 < 13 * 99, "growth ratio at n=100")
    print("PASS kite diameter comparisons at n=100 and growth bound")


def modes():
    # Set X=z^d, L=z*lambda=z^2+1. Multiply the endpoint residual by
    # z^2(lambda-v), with terminal diagonal v and squared edge weight p+1.
    # After clearing denominators both sides have degree at most 4 in z
    # and 1 each in p and X. This interpolation grid proves the identities.
    for z, p, X, sign in product(range(2, 7), (1, 2), (0, 1), (-1, 1)):
        L = z*z + 1
        for v in (0, p):
            residual = ((L*(L-v*z) - (p+1)*z*z)*(X+sign)
                        - (L-v*z)*(X+sign*z*z))
            rhs = (X*z*z + sign*z*z if v == 0
                   else (z+1)*(X*z*z + sign*z))
            check(residual == X*z**4 + sign - p*rhs,
                  f"endpoint z={z} p={p} X={X} sign={sign} v={v}")
    print("PASS both reflection signs in both endpoint identities")


if __name__ == "__main__":
    comet()
    kite()
    modes()
    full_interval()
