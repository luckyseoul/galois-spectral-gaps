"""Integer interval certificate for the double-kite trace comparison."""
from math import isqrt

B = 1 << 112


def iv(x):
    return x if isinstance(x, I) else I(x*B, x*B)


class I:
    """Closed interval [lo/B,hi/B] with outward rounding."""
    __slots__ = ("lo", "hi")

    def __init__(self, lo, hi):
        if lo > hi:
            raise ArithmeticError("inverted interval")
        self.lo, self.hi = lo, hi

    def __add__(self, other):
        y = iv(other)
        return I(self.lo + y.lo, self.hi + y.hi)

    __radd__ = __add__

    def __neg__(self):
        return I(-self.hi, -self.lo)

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return other + (-self)

    def __mul__(self, other):
        y = iv(other)
        v = (self.lo*y.lo, self.lo*y.hi, self.hi*y.lo, self.hi*y.hi)
        return I(min(v)//B, -(-max(v)//B))

    __rmul__ = __mul__

    def __truediv__(self, other):
        y = iv(other)
        if y.lo <= 0:
            raise ArithmeticError("nonpositive divisor")
        return self * I(B*B//y.hi, -(-B*B//y.lo))

    def __rtruediv__(self, other):
        return iv(other) / self

    def __pow__(self, n):
        if n < 0:
            raise ValueError(n)
        z = iv(1)
        for _ in range(n):
            z = z*self
        return z

    def sqrt(self):
        return I(isqrt(B*self.lo), isqrt(B*self.hi)+1)

    def mag(self):
        return max(-self.lo, self.hi)

    def __repr__(self):
        return f'[{self.lo},{self.hi}]/{B}'


def logrel(t):
    # log(1+t)/t via 2 atanh(t/(2+t))/t, including t=0.
    q = t/(2+t)
    if 3*q.mag() > B+4:
        raise ArithmeticError("log range")
    h = q*q
    p = iv(0)
    for j in reversed(range(36)):
        p = p*h + iv(1)/(2*j+1)
    return (2/(2+t))*(p+I(0, 1))


def exprel(t):
    # (exp(t)-1)/t, including t=0.
    if t.mag() > B:
        raise ArithmeticError("exp range")
    p = iv(1)
    for j in range(32, 1, -1):
        p = 1+t*p/j
    return p+I(-1, 1)


LOG2 = logrel(iv(1))


def log_int(m):
    k = m.bit_length()-1
    h = iv(m)/(1 << k)-1
    return k*LOG2+h*logrel(h)


def bounds(lo, hi):
    # x = 1/w, Y = 1/log w, Z = log(w)/w; all three decrease.
    L = log_int(lo)
    U = log_int(hi) if hi else None
    x = I(B//hi if hi else 0, -(-B//lo))
    Y = I((1/U).lo if hi else 0, (1/L).hi)
    Z = I((U/hi).lo if hi else 0, (L/lo).hi)
    S = (1+4*x).sqrt()
    R = ((1+x)*(1+5*x)).sqrt()
    P, Q = (1+S)/2, (1+x+R)/2
    m = (2+5*x)/(R+S)
    k = (1+m)/2
    l = (5-(6+5*x)/(1+R)-4/(1+S))/(2*(R+S))
    T = logrel(x/P)/P
    D = k/P*logrel(x*k/P)
    E = l/(P+x)*logrel(x*x*l/(P+x))
    c = S/(1+x)/(1-(x/P)**2)**2
    C = R/(1+2*x)/(1-(x/Q)**2)**2
    h = Q-1
    b = c/C-1
    # eta = log(F_plus/F), enclosed under the near-equality hypothesis.
    err = I(-B, B)*x**4
    U0 = 2*h*logrel(h) + b*logrel(b) + err
    A = (2+Y*U0)/D
    Fexp = (2*Z*E-T*U0)/D
    f = S*P**4/((1+x)*(2*P+x)**2)*(1+Fexp*exprel(Fexp))

    def lr(v):
        return v*logrel(x*v)

    J = Y*(lr(m/S)-lr(1/(1+x))+4*D-2*lr(2*k/(2*P+x))+2*lr(1/Q))
    v = k/(P*(Q+x))
    J += A*v*logrel(x*x*v)
    W = f*J*exprel(Z*J)
    H = -(12*Y/(2+x)+(12*A+44*x*Y)/(4-x*x)+72*x*x*Y/(4-x*x)**2)/16
    return x, Y, Z, W, H


def verify(lo, hi):
    x, Y, Z, W, H = bounds(lo, hi)
    chi = (0, 1, -1)
    for i in range(3):
        h = H+Y*(chi[i]/(1+2*x)-chi[i-1]/(1+x))
        for d in (h+W, h-W):
            # Exclude the interval around 0 and stay within a quarter turn.
            margin = (x**3*Y).hi
            if not (d.lo > margin or d.hi < -margin):
                return False
            if (d*Z).mag()+(x**4).hi >= B//4:
                return False
    return True


def cover(lo, hi):
    if verify(lo, hi):
        return 1
    if lo == hi:
        raise ArithmeticError((lo, bounds(lo, hi)))
    mid = (lo+hi)//2
    return cover(lo, mid)+cover(mid+1, hi)


def main():
    from math import factorial
    from fractions import Fraction
    q = Fraction(334, 1000)
    if (3*q*B < B+4 or B*q**72 >= 73*(1-q*q) or 2*B >= factorial(33)):
        raise ArithmeticError("series remainder")
    if not verify(1 << 44, None):
        raise ArithmeticError("tail")
    print("PASS unbounded trace tail")
    total = sum(cover(1 << j, (2 << j)-1) for j in range(5, 44))
    print("PASS trace separation on", total, "finite intervals")


if __name__ == "__main__":
    main()
