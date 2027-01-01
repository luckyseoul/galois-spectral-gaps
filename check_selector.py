"""Optional rational checks for Theorem 5.6 and independent selector regressions.

The proof in Sections 5.6–5.11 is self-contained. This script checks the
displayed arithmetic and tests the implementation using tridiagonal inertia.
"""
import sys
from fractions import Fraction as F
from math import isqrt
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import optimal_clique as sel


def check(ok, label="arithmetic check"):
    if not ok:
        raise ArithmeticError(label)


def correction(L):
    return L*L/2 - 13*L/16 + F(3, 4)


def lower_error(L):
    return 5*L**2 + 30*L + 55


def upper_error(L):
    return F(7, 10)*L**3 + 8*L**2 + 33*L + 55


def cubic_coefficients(f):
    """Recover the monomial coefficients of a polynomial of degree at most 3."""
    a, b, c, d = [f(F(i)) for i in range(4)]
    third = (d - 3*c + 3*b - a)/6
    second = (c - 2*b + a)/2 - 3*third
    return a, b - a - second - third, second, third


def taylor_bounds():
    # The two coefficientwise inequalities just after the bound on W +/- H.
    def slack(L, upper):
        j = 2*L + 4
        E = (32*L + 70 + (6*L + 7)*L + j*(6*L + 23))/4 + 2*L + 6
        if not upper:
            return lower_error(L) - E - 6
        second = (3*j/16)*((F('1.2')*L + F('.75'))**2 + j*j/12)
        return upper_error(L) - E - 6 - second

    for upper in (False, True):
        coeff = cubic_coefficients(lambda L: slack(L, upper))
        check(min(coeff) >= 0, ("Taylor coefficients", upper, coeff))

    # Left endpoints of the decreasing terms, using log(32) < 7/2,
    # exp(6) > 400 and exp(9) > 8000.
    L, x = F(7, 2), F(1, 32)
    check((2*L+2)*x + (6*L+23)*x*x < F('.34'), "exponential remainder")
    check(x*((7*L+27)/8 + x*(L*L/2+5*L/16+F(1, 4))
             + upper_error(L)*x*x) < F('.22'), "quarter residue")
    check(1-(13*L/16+F(9, 4))*x-lower_error(L)*x*x > F(1, 2), "positive C")
    check(x*correction(L)+upper_error(L)*x*x < F('.43'), "log(32) endpoint")
    L, x = F(6), F(1, 400)
    check(x*correction(L)+upper_error(L)*x*x < F('.04'), "L=6 endpoint")
    L, x = F(9), F(1, 8000)
    check(x*(correction(L)-L+F(13, 16))+2*upper_error(L)*x*x < F('.01'),
          "derivative at L=9")
    print("PASS one-sided Taylor coefficients and endpoint inequalities")


def series(t, m):
    return 2 * sum(t**(2*i+1)/(2*i+1) for i in range(m))


def tail(t, m):
    return 2*abs(t)**(2*m+1)/((2*m+1)*(1-t*t))


def transition():
    t = F(1, 3)
    check(abs(series(t, 10)-F('0.693147181'))+tail(t, 10) < F(1, 10**9))
    for w, digits in [(59454, '10.99295818'), (59455, '10.99297500')]:
        a = F(w-65536, w+65536)
        logw = 16*series(t, 10) + series(a, 4)
        err = 16*tail(t, 10) + tail(a, 4)
        lo, hi = F(digits), F(digits)+F(1, 10**8)
        check(err < F(2, 10**10))
        check(lo < logw-err < logw+err < hi)
        L = hi if w == 59454 else lo
        value = (L-11)*w*w/8 + w*correction(L)
        if w == 59454:
            check(value < -5480 and upper_error(hi) < 2320, "upper sign")
        else:
            check(value > 1900 and lower_error(hi) < 990, "lower sign")
        print("PASS w =", w, "scaled leading term", "< -5480" if w == 59454 else "> 1900")


def inputs(w):
    b = F(w+2)
    for _ in range(4):
        b = (b+w*(w+4)/b)/2
    z = (w+b)/2
    return z, b/(w+1)/(1-1/z**2)**2


def crossovers():
    entries = """
    5.064 8.597 13.308 18.558 24.193 30.141
    36.353 42.798 49.449 56.286 63.294 70.459
    77.769 85.215 92.787 100.479 108.283 116.193
    124.205 132.313 140.512 148.800 157.172 165.624
    174.154 182.759 191.435 200.182 208.995 217.874 226.816
    """.split()
    check(len(entries) == 31)
    check(tail(F('.17'), 4) < F(3, 10**8))
    check(tail(F('.26'), 4) < F(13, 10**7))
    e = F('.35')
    for _ in range(4):
        e = e*e/(2+2*e)
    check(e < F(1, 10**12), "Newton error")
    for w, entry in enumerate(entries, 1):
        k = 4 + sum(w > end for end in (2, 4, 7, 11, 17, 24))
        z, c = inputs(w)
        y, b = inputs(w+1)
        T = y*y*c/b
        t, v = (T-2**k)/(T+2**k), (y-z)/(y+z)
        check(abs(t) < F('.17'))
        check(0 < v < F('.26' if w == 1 else '.17'))
        d0 = (k*F('.693147181')+series(t, 4))/series(v, 4)
        check(abs(d0-F(entry)) < F('.0005'))
        if w == 29:
            check(F('-.0323') < t < F('-.0321'))
            check(F('.0163') < v < F('.0165'))
            check(F('208.9953') < d0 < F('208.9955'))
        # Logarithm errors include a generous allowance for both radical replacements.
        err = k*F(1, 10**9)+tail(t, 4)+F(12, 10**12)
        err += d0*(tail(v, 4)+F(2, 10**12))
        check(err < F(1, 10**5))
        check(abs(d0-F(entry))+(w+3)*err < F('.002'))
        j = int(F(entry))
        check(sel._compare(w, j) == 1 and sel._compare(w, j+1) == -1,
              ("integer score switch", w))
        if w >= 2:
            margin = F('.39' if w == 2 else '.002' if w == 29 else '.12')
            check(abs(F(entry)-round(F(entry)))-F('.002') > margin)
            rho = error(w, 7)
            check(margin/(w+3) > 3*rho, ("transfer margin", w))
    print("PASS 31 crossover values, integer score switches and transfer margins")


def sign_test(w, d, mode, bound):
    expected, t = bound[0], F(bound[1:])
    a, b = 0, 1
    for _ in range(d-1):
        a, b = b, t*b-a
    value = ((t-w)*t-(w+1))*b-(t-w)*(a+mode)
    check(b > 0 and t > w)
    check({'<': value > 0, '>': value < 0, '=': value == 0}[expected])


def short_paths():
    rows = [
        ('<2.31', '>2.11', '>3.30', '<2.80'),
        ('<2.28', '>2.17', '>3.17', '=3'),
        ('>2.2630', '<2.1987', '<3.1285', '>3.0644'),
        ('>2.25', '<2.215', '<3.11', '>3.08'),
    ]
    for d, row in enumerate(rows, 3):
        for i, bound in enumerate(row):
            sign_test(1+i//2, d-2*(i//2), (-1)**i, bound)
        a, b, c, e = [F(val[1:]) for val in row]
        check(a-b < c-e if d < 5 else a-b > c-e)
    sign_test(1, 5, 1, '<2.27')
    sign_test(1, 2, 1, '<2.35')
    sign_test(1, 2, -1, '=2')
    for n in range(9, 13):
        check(2/(F('2.1')*(n-5)) < F(24, (n+1)**2))
    check(2*F(2, 3)**7 < F(24, 14**2))
    for w, d in ((3, 6), (2, 5)):
        check(F('1.8')*(w+F('2.25'))**(d-3) < (w+F('.6'))**(d-1),
              ("short path", w, d))
    check(F('1.8')*F('4.25')**3 < 144, "P5(3)")
    check(F('3.4')*F('1.56')*F('1.68')**2*(F('1.68')/F('2.6'))**4
          < F('2.92'), "triangle tail")
    print("PASS 19 hub substitutions, short paths and triangle tail")


def error(w, d):
    """Bound both relative errors in Lemma 5.7 using lower bounds on z."""
    scale = 1 << 80

    def bound(i, a):
        z = F(i*scale+isqrt(i*(i+4)*scale**2), 2*scale)
        return 32*(8*(a+2)/z**(a+1))**2

    return max(bound(w, d), bound(w+1, d-2))


# Independent tests below. No inertia calculation is used in the proof.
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


def initial_steps():
    for n in range(6, 13):
        check(step(n, 2) == (1 if n == 6 else -1), ("path", n))
    for r, k in [(3, 64386), (4, 63984)]:
        low, high = sturm(10, r)
        check(k*2**80 < low*10**6 < high*10**6 < (k+1)*2**80, "order 10")
    # Retain the old short-path sample as an implementation regression.
    cuts = [14, 7, 6] + [5]*5 + [4]*23
    short = 0
    for w, m in enumerate(cuts, 1):
        for d in range(3, m):
            n, r = d+2*w+3, w+2
            check(step(n, r) == sel.exact_step(n, r), ("short", w, d))
            short += 1
    print("PASS 7 path comparisons and", short, "short nonpath regressions")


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
    taylor_bounds()
    transition()
    crossovers()
    short_paths()
    initial_steps()
    regression()
    large_switches()
