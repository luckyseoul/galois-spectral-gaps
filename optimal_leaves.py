"""Exact minimizing leaf count per hub for one integer order n >= 200.

Uniform rounding in galois-spectral-gaps.pdf makes every adjacent
comparison on the candidate interval a strict integer comparison.
"""
from argparse import ArgumentParser


def exact_step(n, q):
    """Return the sign of g_n(q+1) - g_n(q) for adjacent candidates."""
    if not (isinstance(n, int) and n >= 200 and
            isinstance(q, int) and 17 <= q < n//4-2):
        raise ValueError("require n >= 200 and adjacent candidates q, q+1")
    A = n-2*q-4
    # Numerator and denominator of S_q(A), without reducing the fraction.
    p = q**(A+10) * (q+2)**2
    d = (q+1)**(A+6) * (q-1)**4
    if p == d:
        raise ArithmeticError("uniform rounding excludes equality")
    return 1 if p > d else -1


def optimal_leaves(n):
    """Return k = q+1 at the unique minimum by discrete convexity."""
    if not isinstance(n, int) or n < 200:
        raise ValueError("the proof applies to integers n >= 200")
    left, right = 17, n//4-2
    while left < right:
        q = (left+right)//2
        if exact_step(n, q) > 0:
            right = q
        else:
            left = q+1
    return left+1


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("n", type=int, help="one order, at least 200")
    print(optimal_leaves(parser.parse_args().n))
