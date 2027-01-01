"""Exact minimum-gap clique size for double kites of every order n >= 4.

Each step compares two quadratic numbers by integer arithmetic. No floating
point, numerical eigenvalues, precision settings or external packages.
"""
from argparse import ArgumentParser
from math import isqrt


def _sign(x):
    return (x > 0) - (x < 0)


def _one(a, b, d):
    """Sign of a + b sqrt(d), d positive."""
    if not a:
        return _sign(b)
    if a*b >= 0:
        return _sign(a)
    return _sign(a)*_sign(a*a - d*b*b)


def _two(a, b, d, c, e):
    """Sign of a + b sqrt(d) + c sqrt(e), including dependent radicals."""
    left = _one(a, b, d)
    if not left:
        return _sign(c)
    if left*c >= 0:
        return left
    return left*_one(a*a + b*b*d - c*c*e, 2*a*b, d)


def _score(w, a):
    """Return A, B, D, H with score (A + B sqrt(D))/H, H positive."""
    # Pairs represent i + j*z, where z**2 = w*(z+1).
    def mul(x, y):
        i, j = x
        k, l = y
        t = w*j*l
        return i*k + t, i*l + j*k + t

    power = (1, 0)
    base = (0, 1)
    while a:
        if a & 1:
            power = mul(power, base)
        a >>= 1
        if a:
            base = mul(base, base)
    u = (w-1, -1)
    i, j = mul(mul(power, (-w, 2)), mul(u, u))
    return w*w*(2*i+w*j), w*w*j, w*(w+4), 2*(w+1)*(2*w-1)**2


def _compare(w, a):
    """Sign of the score at (w,a) minus that at (w+1,a-2)."""
    p, q, d, h = _score(w, a)
    u, v, e, k = _score(w+1, a-2)
    return _two(p*k-u*h, q*k, d, -v*h, e)


def _filter(w, a):
    """Optional outward-rounded dyadic test. Return 0 if inconclusive."""
    scale = 1 << (64 + 6*(w+a).bit_length())

    def data(i):
        # Lower and upper bounds for scale*z and scale*c.
        d = isqrt(i*(i+4)*scale*scale)
        z = (i*scale+d)//2

        def coeff(s, p, up):
            num = s*p**4
            den = (i+1)*(p*p-scale*scale)**2
            return (num + (den-1 if up else 0))//den

        return z, coeff(d, z+1, False), coeff(d+1, z, True)

    def power(p, q, up):
        # Directed rounding of scale*(p/q)**a by repeated squaring.
        b = (scale*p + (q-1 if up else 0))//q
        v, m = scale, a
        inc = scale-1 if up else 0
        while m:
            if m & 1:
                v = (v*b+inc)//scale
            m >>= 1
            if m:
                b = (b*b+inc)//scale
        return v

    z, c0, c1 = data(w)
    Z, C0, C1 = data(w+1)
    # Compare c*Z**2*(z/Z)**a with C, using positive factors.
    if c0*Z*Z*power(z, Z+1, False) > C1*scale**3:
        return 1
    if c1*(Z+1)**2*power(z+1, Z, True) < C0*scale**3:
        return -1
    return 0


def exact_step(n, r):
    """Sign of gap(r+1) - gap(r). Negative means move right."""
    if type(n) is not int or type(r) is not int or not 2 <= r < n//2:
        raise ValueError("require integers 2 <= r < floor(n/2)")
    if r == 2:
        return 1 if n == 6 else -1
    if n == 10 and r == 3:
        return -1
    w, a = r-2, n-2*r+1
    if w >= 32 and a <= w+2:
        return 1
    result = _filter(w, a) or _compare(w, a)
    if not result:
        raise ArithmeticError("the score comparison must be strict")
    return result


def optimal_clique(n):
    """Return the unique minimizing r for DK(r,n-2r)."""
    if type(n) is not int or n < 4:
        raise ValueError("require an integer order n >= 4")
    lo, hi = 2, n//2
    while lo < hi:
        r = (lo+hi)//2
        if exact_step(n, r) > 0:
            hi = r
        else:
            lo = r+1
    return lo


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("n", type=int, help="integer graph order, at least four")
    print(optimal_clique(parser.parse_args().n))
