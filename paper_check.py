"""Fixed arithmetic for the double-comet and double-kite proofs, Python 3.9+.

Run python3 -I -O paper_check.py. Add --details for the all-orders switching
exponents and small-order gap enclosures. All comparisons use exact arithmetic.
The analytic inequalities away from their starting points and the Galois
arguments are treated in the paper.
"""
from argparse import ArgumentParser
from fractions import Fraction
from itertools import combinations, product
from math import comb


def check(condition, label):
    if not condition:
        raise ArithmeticError(label)


def coefficient(q):
    # b(q) in the two double-comet separation arguments.
    return Fraction((q-1)**2*(q+1), q**3)


def switching_exponent(q, t, factor, bits, *, strict):
    # Locate a witness. The two margin checks at the call site certify it
    # independently of the search range or the choice at equality.
    p, d = factor.numerator, factor.denominator
    j = 0
    for i in reversed(range(bits)):
        k = j + 2**i
        delta = p*q**k - d*t**k
        if delta > 0 or (delta == 0 and not strict):
            j = k
    return j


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
    check(8 * 10000 < 200**6, "coarse error below table margin")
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


def uniform_rounding():
    # Evaluate the decreasing bounds at the separate lower endpoints.
    # Squaring removes all radicals, including those for odd A.
    q, A, n = 17, 100, 200
    x, u = Fraction(1, q), Fraction(1, n)
    check((1-u)**n >= Fraction(1, 4), "disk power bound")
    check(2*(1+u+x*x) < 3, "bound on phi")
    check((1-u+x)**2 < 4*(1-u)**3, "bound on G derivative")
    growth = Fraction(A+1, A)
    check(growth**2 < q, "decrease of A^2 / 17^A")
    check((8*A)**2 * x**A < Fraction(1, 16), "4nr < 1/4")
    b = coefficient(q)
    check(8*16 <= 256*b*(1-Fraction(1, 16)), "odd Taylor tail")

    check((1+x)**6 < 2, "V < 2 q^10")
    check(8*(1+x)**2 < 9, "Pade remainder base")
    check((1+x)/(1-x) == Fraction(9, 8), "Pade denominator base")
    check(2*12 < A and 9 < q, "decrease of Pade bounds in q and of tail in A")
    check(4*q**10 * Fraction(9, q)**(A//2) < Fraction(1, 2),
          "scaled Pade remainder < 1/2")

    # Divide 2^18 E by the separation lower bound and use n <= 2A.
    base_squared = Fraction(81, 16*q)
    check(growth**4 * base_squared < 1, "decrease of separation ratio in A")
    ratio = 2**18 * 16 * 4 * A**2 * q**12 * base_squared**(A//2)
    check(ratio < Fraction(1, 2), "separation ratio < 1/2")
    check(256*4*A**2 * x**(A-1) < Fraction(1, 4), "rho < 1/4")
    check(4 <= 8*(1-Fraction(1, 4))**2, "comparison threshold shift")
    check(8*256 == 2048 < 2**18, "strict comparison margin")
    print("PASS uniform rounding constants and growth bounds")


def pade_identities():
    # Regression tests of the polynomial identities for both parities.
    # Coefficients are listed in ascending degree.
    def multiply(p, q):
        out = [0]*(len(p)+len(q)-1)
        for i, a in enumerate(p):
            for j, b in enumerate(q):
                out[i+j] += a*b
        return out

    def pair(A, m):
        label = f"A={A}, m={m}"
        Q = [(-1)**i * comb(2*m-i, m) * comb(A-m+i-1, i)
             for i in range(m+1)]
        coeff = multiply(Q, [comb(A, i) for i in range(A+1)])
        check(coeff[m+1:2*m+1] == [0]*m, f"order of contact {label}")
        check(coeff[2*m+1] == (-1)**m * comb(A+m, 2*m+1),
              f"first remainder coefficient {label}")
        # Compare every coefficient of R_m^(m+1) divided by (m+1)!.
        lead = (-1)**m * comb(A-1, m) * comb(A+m, m+1)
        for j in range(A-m):
            k = 2*m+1+j
            check(coeff[k]*comb(k, m+1) == lead*comb(A-m-1, j),
                  f"remainder derivative {label}, j={j}")
        return coeff[:m+1], Q

    for A in (100, 101, 157, 158, 245, 246, 367, 368):
        h = A//2
        P, Q = pair(A, h)
        P1, Q1 = pair(A, h+1)
        det = [a-b for a, b in zip(multiply(P, Q1), multiply(P1, Q))]
        expected = (-1)**(h+1) * comb(A+h, 2*h+1) * Q1[0]
        check(expected != 0 and det == [0]*(2*h+1) + [expected],
              f"nonzero monomial determinant A={A}")
    print("PASS Pade remainder and determinant identities for selected exponents")


def full_interval():
    # Separation on the full candidate interval. No n enters this test.
    check(18**2 * 1000**2 > 17 * 4001**2, "F(17) > 4.001")
    check(34**2 * 1000**2 < 33 * 5999**2, "F(33) < 5.999")
    check(197**2 * 1000**2 > 196 * 14001**2, "F(196) > 14.001")
    count = 0
    for q in range(17, 34):
        for t in range(q + 1, 196):
            factor = (coefficient(t) / coefficient(q) * t**(t - q))**2
            p, d = factor.numerator, factor.denominator
            j = switching_exponent(q, t, factor, 14, strict=False)
            check(10000*p*q**j > 10001*d*t**j, f"lower {q}, {t}, {j}")
            check(10000*p*q**(j+1) < 9999*d*t**(j+1), f"upper {q}, {t}, {j}")
            count += 1
    check(count == 2890, "full-interval pair count")
    print("PASS 2,890 fixed base pairs (5,780 inequalities)")


def W(q, d):
    return Fraction(8*(d+1)**2, q**d)


def distinct_bounds():
    # For d>=3, W decreases in d and q. Corners of the five regions.
    for q, d in [(11, 3), (11, 4), (10, 5), (6, 6), (2, 15)]:
        check(W(q, d) < Fraction(1, 10), (q, d, "W"))
    check(Fraction(25, 16) < 2, "decreasing W")
    check(Fraction(1, 3) < Fraction(3, 5)**2, "derivative")
    check(2*Fraction(25, 72) < 1-Fraction(25, 720), "Cauchy error")
    check(coefficient(10)-Fraction(1, 10) > Fraction(3, 4), "lower gap bound")
    check(Fraction(10, 13) > Fraction(3, 4)**2, "d=2")
    check(4*Fraction(11, 10)*Fraction(25, 20)**2 < 8, "q=1 against A>=4")
    check(Fraction(3, 4)**2 * 21**4 > 100 * 10**3, "q=1 against A<=3")
    check(max(Fraction(25, 256), Fraction(100, 729)) < Fraction(1, 7),
          "short competitor")
    check(Fraction(11, 70) < Fraction(3, 4), "short path comparison")
    # Large outlier cases, with the square root inequalities squared.
    for q, d in [(34, 6), (2, 332)]:
        gap_sq = Fraction(11, 10)**2 / q**(d-1)
        check(gap_sq < Fraction(1, 1000)**2, (q, d, "gap"))
        check(gap_sq < Fraction(4, (d+8)**2)**2, (q, d, "band separation"))
        check(Fraction(d+9, d+8)**4 < q, (q, d, "spacing growth"))
    for q, low in [(2, 2101), (34, 6001), (196, 14001)]:
        check(Fraction((q+1)**2, q) > Fraction(low, 1000)**2, (q, "F lower"))
    check(4*Fraction(34**2, 33) < Fraction(11999, 1000)**2, "2F(33)")
    print("PASS all-orders bounds and monotonicity endpoints")


def distinct_thresholds(details):
    # a is the shorter path's parameter. Freeze the error bounds
    # at a0=max(5,24-2t). The true value a can be arbitrarily large.
    count = 0
    margin = Fraction(1, 30000)
    max_j = 0
    for q in range(2, 34):
        for t in range(q+1, 196):
            m = 2*(t-q)
            d0 = max(6, 25-2*t)
            e, f = W(q, d0+m), W(t, d0)
            bq, bt = coefficient(q), coefficient(t)
            check(bq > e and bt > f, (q, t, "positive factors"))
            L = q**m * ((bt-f)/(bq+e))**2
            U = q**m * ((bt+f)/(bq-e))**2
            j = switching_exponent(q, t, L, 10, strict=True)
            check(L*q**j > (1+margin)*t**j, (q, t, j, "lower"))
            check(U*q**(j+1) < (1-margin)*t**(j+1), (q, t, j, "upper"))
            if (q, t) == (12, 15):
                check(j == 66, "example switch for bases 12 and 15")
            count += 1
            max_j = max(j, max_j)
            if details:
                print("switch", q, t, j)
    check(count == 5680 and max_j == 637, (count, max_j))
    print("PASS 5,680 base pairs, 11,360 inequalities, margin 1/30000, max j=637")


# Probe points are (2i+1)/D. For every leading minor the characteristic
# polynomial is monic integral. Thus no probe gives a zero pivot.
D = 1 << 48


def above(q, ell, i):
    a = 2*i+1
    prev, cur = 1, a
    changes = int(cur < 0)
    for edge in range(ell+1):
        weight_sq = q+1 if edge in (0, ell) else 1
        prev, cur = cur, a*cur-D*D*weight_sq*prev
        check(cur != 0, "zero leading minor")
        changes += int((prev < 0) != (cur < 0))
    return changes


def bracket(q, ell, rank):
    lo, hi = -1, 16*D
    while hi-lo > 1:
        mid = (lo+hi)//2
        if above(q, ell, mid) >= rank:
            lo = mid
        else:
            hi = mid
    check(above(q, ell, lo) >= rank > above(q, ell, hi), "root rank")
    return 2*lo+1, 2*hi+1


def small_orders(details):
    cases = pairs = 0
    tightest = None
    for n in range(6, 28):
        gaps = []
        for q in range(1, n//2-1):
            ell = n-2*q-2
            x0, x1 = bracket(q, ell, 1)
            y0, y1 = bracket(q, ell, 2)
            check(x0 > y1 > y0 > 0, (n, q, "leading roots"))
            gaps.append((q, x0-y1, x1-y0))
            cases += 1
            if details:
                print("gap", n, q, x0-y1, x1-y0, D)
        if n == 27:
            check(gaps[3:5] == [(4, 6039797882, 6039797886),
                                (5, 6187226128, 6187226132)],
                  "scaled intervals printed in Theorem 4.6")
        for (q, low, high), (t, low2, high2) in combinations(gaps, 2):
            sep = max(low2-high, low-high2)
            check(sep > 0, (n, q, t, "overlap"))
            witness = (sep, n, q, t)
            tightest = witness if tightest is None else min(tightest, witness)
            pairs += 1
    check((cases, pairs) == (132, 440), (cases, pairs))
    print("PASS 132 small cases, 440 within-order comparisons, orders 6..27")
    check(tightest == (147428242, 27, 4, 5), ("closest intervals", tightest))
    sep, n, q, t = tightest
    print(f"Closest interval separation {sep}/{D} at n={n}, q={q}, t={t}")


def kite_data(n, r, shift=0):
    # shift increases both block dimensions, keeping the residue class fixed.
    d, w, h = n-2*r+1, r-2, int(n % 2 == 0)
    a, b = (d+4)//2 + shift, (d+3)//2 + shift
    u, v = w+h, w-h
    if d % 3 == 2:
        b -= 1
        v += 1
    if r == 3:
        if d % 6 == 3:
            a -= 1
            u -= 1
        if d % 6 == 0:
            b -= 1
            v -= 1
        if d % 12 == 7:
            a -= 2
        if d % 12 == 1:
            b -= 2
    check(min(a, b) > 0, (n, r, shift))
    return u*b-v*a, a*b


def kite_mean_order():
    # Each cleared difference has degree <=3 in y. Recover the coefficients
    # of 6 times the polynomial by finite differences at 0,1,2,3.
    for n, order in [(24, 4356), (18, 4356), (14, 5346), (16, 6345),
                     (19, 6354), (15, 4653), (17, 5643)]:
        start = 7 if n == 15 else 6
        sizes = list(map(int, str(order)))
        for i, j in zip(sizes, sizes[1:]):
            values = []
            for y in range(4):
                shift = start + y - (n-1)//2
                p, q = kite_data(n, i, shift)
                u, v = kite_data(n, j, shift)
                values.append(u*q-p*v)
            a, b, c, d = values
            f1, f2, f3 = b-a, c-2*b+a, d-3*c+3*b-a
            coef = [6*a, 6*f1-3*f2+2*f3, 3*f2-3*f3, f3]
            if (n, i, j) == (24, 3, 5):
                check(coef == [0]*4, "trace tie")
            else:
                check(coef[0] > 0 and min(coef) >= 0, (n, i, j, coef))
    print("PASS kite trace inequalities and the identity for 12 | n")


def kite_initial():
    z = Fraction(6, 5)
    check(z**3+z**2-2*z-1 < 0, "seventh root cutoff")
    from math import gcd

    def primitive(k):
        # Sum of the primitive roots by divisor inversion.
        return 1 if k == 1 else -sum(primitive(j) for j in range(1, k) if k % j == 0)

    def cosine(k):
        return Fraction(2*primitive(k), sum(gcd(j, k) == 1 for j in range(k)))

    expected = ["2/3 1", "0 -5/3", "0 1/2 1", "-1/2 -1/12 -7/3",
                "2/5 1/6 2/3 1", "0 1/5 -1/6 -3", "1/3 2/3 1/12 2/3 1",
                "-1/3 -1/3 -1/10 -1/4 -11/3"]
    for n, row in enumerate(expected, 6):
        m = [cosine(2*n+2)-cosine(n+1)]
        for r in range(3, n//2+1):
            m.append(Fraction(*kite_data(n, r)) if n >= 8 else
                     (Fraction(1) if n == 6 else Fraction(1, 3)-2))
        check(m == list(map(Fraction, row.split())), ("initial means", n, m))
    X = Fraction(11, 5)
    check(X-2/(X-1)-X/(X*X-1) == Fraction(-19, 480), "pendant path")
    for r, c in enumerate([Fraction(3, 2), Fraction(2), Fraction(3), Fraction(9, 2)], 3):
        n = 13 if r == 3 else 14
        check(c+1/c <= (X if r == 3 else r-1), ("path base", r))
        check(2*(n+1)**2 < 24*c**(n-2*r) and (n+2)**2 < c*(n+1)**2,
              ("path estimate", r))
    check(2*8**4 < 24*5**4 and 9**4 < 5*8**4, "totient comparison")
    print("PASS kite initial means and path bounds")


def kite_22():
    # Independent integer inertia regression. Every trial has odd numerator
    # over a power of two, so no monic integral leading minor vanishes.
    scale = 1 << 64

    def count(r, j):
        size = 22-2*r+4
        p, q, changes = 0, 1, 0
        for i in range(size):
            diag = r-2 if i in (0, size-1) else 0
            weight = r-1 if i in (1, size-1) else 1
            p, q = q, (2*j+1-diag*scale)*q-scale**2*weight*p
            check(q != 0, "kite pivot")
            changes += (p < 0) != (q < 0)
        return changes

    def root(r, rank):
        lo, hi = 0, r*scale
        while hi-lo > 1:
            mid = (lo+hi)//2
            if count(r, mid) >= rank:
                lo = mid
            else:
                hi = mid
        check(count(r, lo) >= rank > count(r, hi), "kite root")
        return 2*lo+1, 2*hi+1

    for r, center, mean in [(5, 45198000, Fraction(1, 4)),
                            (6, 48694881, Fraction(1, 21))]:
        a, b = root(r, 1)
        c, d = root(r, 2)
        check((center-1)*scale < (a-d)*10**15 < (b-c)*10**15 < (center+1)*scale,
              ("kite gap at 22", r))
        check(Fraction(*kite_data(22, r)) == mean, ("mean at 22", r))
    print("PASS both kite gap intervals and means at order 22")


def kite():
    kite_mean_order()
    kite_initial()
    kite_22()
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
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--details", action="store_true",
                        help="print switch q t j and gap n q lower upper denominator")
    args = parser.parse_args()
    comet()
    uniform_rounding()
    pade_identities()
    kite()
    modes()
    full_interval()
    distinct_bounds()
    distinct_thresholds(args.details)
    small_orders(args.details)
