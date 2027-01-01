"""Exact finite part of the selector proof and independent regression tests."""
import sys
from fractions import Fraction as F
from math import isqrt
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import optimal_clique as sel
import trace_certificate as trace


def check(ok, label):
    if not ok:
        raise ArithmeticError(label)


def above(n, r, j, scale):
    # Compressed tridiagonal path at (2j+1)/scale. This works for r=2 too.
    size = n-2*r+4
    p, q, count = 0, 1, 0
    for i in range(size):
        diag = r-2 if i in (0, size-1) else 0
        sq = r-1 if i in (1, size-1) else 1
        p, q = q, (2*j+1-diag*scale)*q-sq*scale*scale*p
        check(q != 0, "pivot")
        count += (p < 0) != (q < 0)
    return count


def bracket(n, r, rank, scale):
    l, h = -1, r*scale
    while h-l > 1:
        j = (l+h)//2
        if above(n, r, j, scale) >= rank:
            l = j
        else:
            h = j
    check(above(n, r, l, scale) >= rank > above(n, r, h, scale), "rank")
    return 2*l+1, 2*h+1


def sturm(n, r, bits=80):
    scale = 1 << bits
    a, b = bracket(n, r, 1, scale)
    c, d = bracket(n, r, 2, scale)
    return a-d, b-c


def step(n, r, bits=80):
    a, b = sturm(n, r, bits)
    c, d = sturm(n, r+1, bits)
    check(min(a, c) > 0 and (c > b or a > d), ("overlap", n, r))
    return 1 if c > b else -1


def score_bounds(w, a):
    m = 1 << 80
    d = isqrt(w*(w+4)*m*m)
    p, q = F(w*m+d, 2*m), F(w*m+d+1, 2*m)
    c0 = F(d, m*(w+1))/(1-1/q**2)**2
    c1 = F(d+1, m*(w+1))/(1-1/p**2)**2
    return c0*p**a, c1*q**a


def error(w, a):
    m = 1 << 80
    z = F(w*m+isqrt(w*(w+4)*m*m), 2*m)
    return 32*(8*(a+2)/z**(a+1))**2


def finite():
    for n in range(6, 13):
        check(step(n, 2) == (1 if n == 6 else -1), ("path", n))
    for r, k in [(3, 64386), (4, 63984)]:
        low, high = sturm(10, r)
        check(k*2**80 < low*10**6 < high*10**6 < (k+1)*2**80, "order 10")
    switches = [5, 8, 13, 18, 24, 30, 36, 42, 49, 56, 63, 70, 77, 85,
                92, 100, 108, 116, 124, 132, 140, 148, 157, 165, 174,
                182, 191, 200, 208, 217, 226]
    cuts = [14, 7, 6] + [5]*5 + [4]*23
    short = 0
    for w, (m, j) in enumerate(zip(cuts, switches), 1):
        rho = max(error(w, m), error(w+1, m-2))
        check(rho < F(1, 2), ("error", w))
        for a in (j, j+1, max(m, j+1)):
            l, h = score_bounds(w, a)
            L, H = score_bounds(w+1, a-2)
            e = rho if a >= m else 0
            check(l*(1-e) > H*(1+e) if a == j else L*(1-e) > h*(1+e),
                  ("switch", w, a))
        for a in range(3, m):
            n, r = a+2*w+3, w+2
            actual = step(n, r)
            sign = 1 if a <= j else -1
            check(actual == (-sign if (w, a) == (1, 5) else sign),
                  ("short", w, a))
            short += 1
    print("PASS 7 path comparisons,", short, "short nonpath comparisons,",
          len(switches), "unbounded exponent ranges")


def large_switches():
    # Propose four probes from the center z+1/z and the half-width 1/F.
    # Only the exact determinant counts certify these brackets.
    def gap(n, r):
        w, a = r-2, n-2*r+1
        bits = ((w+2)**a).bit_length()+24
        scale = 1 << bits
        D = isqrt(w*(w+4)*scale**2)
        z = (w*scale+D)//2
        mid = z + scale**2//z
        p, q, d, h = sel._score(w, a)
        half = (h*scale**2)//(p*scale+q*D)
        radius = 32
        probes = [(mid+k*half+t*radius)//2 for k in (-1, 1) for t in (-1, 1)]
        check([above(n, r, j, scale) for j in probes] == [2, 1, 1, 0],
              ("probe counts", n, r))
        l, u, v, h = probes
        return F(2*(v-u), scale), F(2*(h-l), scale)

    for w, n0 in ((12, 97), (23, 206), (29, 269), (32, 302), (34, 324)):
        r = w+2
        for n, sign in ((n0, 1), (n0+1, -1)):
            l, u = gap(n, r)
            L, U = gap(n, r+1)
            check(L > u if sign == 1 else l > U, ("inertia switch", n, r))
            check(sel.exact_step(n, r) == sign, ("selector switch", n, r))
            check(sel.optimal_clique(n) == r+(sign < 0), ("minimum", n, r))
    print("PASS independent inertia on both sides of five larger switches")


def regression():
    for bad in (3, True, 10.5):
        try:
            sel.optimal_clique(bad)
        except ValueError:
            continue
        raise AssertionError(bad)
    for n in range(4, 37):
        winner = 2
        for r in range(2, n//2):
            sign = step(n, r, 124)
            check(sel.exact_step(n, r) == sign, ("step", n, r))
            if sign == -1:
                winner = r+1
        check(sel.optimal_clique(n) == winner, ("winner", n))
    for w in (1, 2, 3, 8, 20, 29, 31, 32, 34, 100, 250):
        a = 3
        while sel._filter(w, a) > 0:
            a *= 2
        l, h = 3, a
        while h-l > 1:
            mid = (l+h)//2
            if sel._filter(w, mid) > 0:
                l = mid
            else:
                h = mid
        for j in (l, h):
            check(sel._filter(w, j) == sel._compare(w, j), ("dyadic filter", w, j))
    print("PASS independent inertia at every order 4 through 36 and filter checks")


if __name__ == "__main__":
    finite()
    trace.main()
    regression()
    large_switches()
