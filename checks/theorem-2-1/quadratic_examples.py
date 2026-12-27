"""Exact checks of the two quadratic examples attached to Theorem 2.1.

Elements of Q(sqrt d) are pairs (a, b) = a + b*sqrt(d) with rational a, b.
G = {identity, s}, where s(a, b) = (a, -b). B = 1 throughout.
Run with assertions enabled:  python3 -I quadratic_examples.py
"""
from fractions import Fraction as F
if not __debug__:
    raise RuntimeError("Run without -O so the assertions execute.")

def sign(z, d):
    """Exact sign of a + b*sqrt(d)."""
    a, b = z
    if b == 0:
        return (a > 0) - (a < 0)
    if a == 0 or (a > 0) == (b > 0):
        return 1 if (a > 0 or (a == 0 and b > 0)) else -1
    # opposite signs: compare a^2 with b^2 d
    s = 1 if a > 0 else -1
    return s if a * a > b * b * d else -s

def sub(x, y): return (x[0] - y[0], x[1] - y[1])
def neg(x): return (-x[0], -x[1])
def sq(x, d): return (x[0] ** 2 + d * x[1] ** 2, 2 * x[0] * x[1])
def conj(x): return (x[0], -x[1])
def absval(x, d): return x if sign(x, d) >= 0 else neg(x)
def gt(x, y, d): return sign(sub(x, y), d) > 0
B = (F(1), F(0))

def admissible(x, y, d):
    """Conditions (i)-(iii) of Theorem 2.1 with B = 1 in Q(sqrt d)."""
    g = sub(x, y)
    assert gt(x, y, d) and gt(y, (F(3), F(0)), d), "(i): y > 3B"
    assert gt(sub(y, B), g, d), "(i): g < y - B"
    allowed = {x, neg(x), y, neg(y)}
    for z in (x, y):
        for w in (z, conj(z)):
            if gt(absval(w, d), B, d):
                assert w in allowed, "(ii)"
    for sx, sy in ((x, y), (conj(x), conj(y))):
        if not gt(absval(sx, d), B, d) and not gt(absval(sy, d), B, d):
            assert absval(sub(sx, sy), d) != g, "(iii)"
    return g

def graph(x, y, d):
    S = frozenset({sq(x, d), sq(y, d)})
    sS = frozenset(conj(v) for v in S)
    edges = {S, sS}
    verts = set().union(*edges)
    return S, edges, verts

def report(name, pair, pair2, d):
    g = admissible(*pair, d)
    g2 = admissible(*pair2, d)
    assert g == g2, "same gap"
    assert not gt(pair[0], pair2[0], d), "x <= x'"
    S, E, V = graph(*pair, d)
    S2, E2, V2 = graph(*pair2, d)
    gs = f"{g[0]}" + (f" + ({g[1]})*sqrt({d})" if g[1] else "")
    print(f"{name}: d={d}, gap={gs}, |E|={len(E)}, |V|={len(V)}, |E'|={len(E2)}, |V'|={len(V2)}")
    return S, E, V, S2, E2, V2

# Example 2.2 (sharpness of case (b)): (5, sqrt17) and (9, 4 + sqrt17) in Q(sqrt17).
d = 17
S, E, V, S2, E2, V2 = report("sharpness", ((F(5), F(0)), (F(0), F(1))),
                             ((F(9), F(0)), (F(4), F(1))), d)
assert len(E) == 1 and len(V) == 2          # one edge {25, 17}
assert len(E2) == 2 and len(V2) == 3        # a path on three vertices through 81
(common,) = set.intersection(*[set(e) for e in E2])
assert common == (F(81), F(0))

# Isolated-edge example: (5, 4) and ((sqrt101 + 1)/2, (sqrt101 - 1)/2) in Q(sqrt101).
d = 101
h = F(1, 2)
S, E, V, S2, E2, V2 = report("isolated edge", ((F(5), F(0)), (F(4), F(0))),
                             ((h, h), (-h, h)), d)
assert len(E) == len(E2) == 1 and len(V) == len(V2) == 2   # case (a)
assert all(conj(v) == v for v in V)                         # s fixes 25 and 16
assert all(conj(v) != v and conj(v) in V2 for v in V2)      # s swaps the primed squares
# An equivariant bijection phi would satisfy phi(v) = phi(s v) = s phi(v) for v = 25,
# so phi(25) would be fixed by s. No primed vertex is fixed, so no such phi exists.
assert not any(conj(w) == w for w in V2)
print("No G-equivariant vertex bijection exists for the isolated-edge example.")
print("All quadratic checks passed.")
