"""Optional SymPy audit of the reflection factors in Lemma 5.1."""
import sys
from fractions import Fraction
from pathlib import Path

from sympy import Matrix, Poly, Symbol, factor_list

# Run with python3 -I to exclude user site packages and the current directory.
sys.path.insert(0, str(Path(__file__).resolve().parent))
from paper_check import kite_data

X = Symbol("X")


def blocks(r, s):
    """Factor the two rational reflection blocks in a basis of cluster sums."""
    m = s + 4
    J = Matrix.zeros(m)
    J[0, 0] = J[-1, -1] = r - 2
    for i in range(m - 1):
        J[i, i + 1] = r - 1 if i == m - 2 else 1
        J[i + 1, i] = r - 1 if i == 0 else 1

    for sign in (1, -1):
        size = (m + (sign == 1)) // 2
        V = Matrix.zeros(m, size)
        for i in range(size):
            V[m - 1 - i, i] = sign
            V[i, i] = 1
        C = (J * V)[:size, :]
        assert V * C == J * V
        P = C.charpoly(X).as_expr()
        factors = factor_list(P, X)[1]
        assert all(k == 1 for f, k in factors)
        # Each block has one eigenvalue above 2 in these cases.
        top = [Poly(f, X) for f, k in factors if f.subs(X, 2) < 0]
        assert len(top) == 1, (r, s, factors)
        Q = top[0]
        yield Q.degree(), -int(Q.nth(Q.degree() - 1)), Poly(P, X).exquo(Q).as_expr()


def main():
    if not __debug__:
        raise RuntimeError("Run this independent audit without -O.")
    cases = ([(3, s) for s in range(2, 14)] + [(4, s) for s in range(6)]
             + [(5, 12), (6, 10), (7, 0), (7, 1), (7, 2), (8, 7)])
    for r, s in cases:
        (a, u, F), (b, v, G) = blocks(r, s)
        assert (u*b - v*a, a*b) == kite_data(2*r + s, r)
        assert F == (X-1 if r == 3 and s % 6 == 2 else
                     X**2-3 if r == 3 and s % 12 == 6 else 1)
        assert G == (X+1 if s % 3 == 1 else X-1 if r == 3 and s % 6 == 5 else
                     X**2-3 if r == 3 and s % 12 == 0 else 1)
        print(r, s, 'degrees', a, b, 'traces', u, v,
              'mean', Fraction(u, a) - Fraction(v, b))
    print("PASS independent reflection blocks", 2*len(cases))


if __name__ == "__main__":
    main()
