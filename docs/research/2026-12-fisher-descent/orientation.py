"""Identify a half-divisor class from the deck transformation of C8/C7.

The caller must prove that div(f) is even and supply values at one
point and its translate by T, with certified coefficient error exponents.
No global normalization of f is required.
"""

from fractions import Fraction as R
from math import lcm
from pathlib import Path

from eta_lift import (
    INPUT,
    input_data,
    multiply,
    norm,
    rational_square,
    square_in_algebra,
    vp,
)


def targets(i, p=3, path=Path(".")):
    A, B, _, d, s, _, _ = input_data(i, path)
    assert p > 0 and rational_square(d, p) and not rational_square(B, p)
    # Kummer values of T=(0,0) in Q_p[r], labelled by the class of
    # the half-divisor. T2 corresponds to theta=(-A+s*r)/2.
    return d, {
        "O": (1, 0),
        "T": (B, 0),
        "T2": (R(A, 2), R(-s, 2)),
        "T3": (R(A, 2), R(s, 2)),
    }


def certified_pair(v, d, p, e):
    a, b = map(R, v)
    N = norm((a, b), d)
    assert N
    if e is not None:
        assert e + min(vp(a, p), vp(b, p)) - vp(N, p) > 2 * (p == 2)
    return a, b


def identify(i, value, translated, p=3, precision=(None, None), path=Path(".")):
    """Return O, T, T2, or T3, given f(P), f(P+T) as pairs in basis 1,r.

    For each pair the supplied precision exponent must hold for both
    coefficients. None means exact. Assumes p is a split prime and B
    is a local nonsquare. Does not prove the even-divisor hypothesis.
    """
    d, tests = targets(i, p, path)
    a = certified_pair(value, d, p, precision[0])
    b = certified_pair(translated, d, p, precision[1])
    quotient = multiply(a, b, d)  # inverse = itself in squareclasses
    matches = []
    for label, target in tests.items():
        x, y = multiply(quotient, target, d)
        D = lcm(x.denominator, y.denominator)
        if square_in_algebra((int(x * D**2), int(y * D**2)), d, p):
            matches.append(label)
    assert len(matches) == 1
    return matches[0]


def test(i):
    d, tests = targets(i)
    assert norm(tests["T2"], d) == norm(tests["T3"], d) == tests["T"][0]
    # Synthetic tests of every class, with a nonrational multiplier
    # and square factors. These are not actual values on C8.
    a = (R(2, 81), R(7, 5))
    g = (R(11, 13), R(3, 2))
    b = multiply(a, multiply(g, g, d), d)
    for label, q in tests.items():
        c = multiply(b, q, d)
        assert identify(i, a, c) == identify(i, c, a) == label
        v = c[0] + 3**50, c[1] - 2 * 3**50
        assert identify(i, a, v, precision=(None, 50)) == label
    try:
        identify(i, a, b, precision=(-1000, -1000))
    except AssertionError:
        pass
    else:
        raise AssertionError("insufficient precision accepted")
    print(i, "p=3 split, B nonsquare, four test classes distinguished")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    for row in INPUT:
        test(row)
