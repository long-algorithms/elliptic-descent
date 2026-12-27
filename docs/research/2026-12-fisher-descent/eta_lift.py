"""First-level input for the mixed Sel_16 x Sel_2 pairing on rows 12,16.

The quadratic coordinate corresponds to theta=(-A+s*r)/2, r^2=d,
s=sqrt((A^2-4B)/d)>0. For the mixed Hilbert formula use delta=bar(u).
All membership and support checks use integer arithmetic.
"""

import json
import sys
from fractions import Fraction as R
from math import gcd, isqrt
from pathlib import Path

from sympy import isprime, sqrt_mod

from check_four import hilbert

# d, eta, X, Y, Z, t with u=t(X+Y*r) and X^2-dY^2=eta*Z^2.
INPUT = {
    12: (828680528299, -6571815, -9519502, 89, 31385, -86),
    16: (288950584484881, 26093989, -1899955883, 38, -349785, -296763841),
}


def vp(a, p):
    if not a:
        return float("inf")
    if isinstance(a, R):
        return vp(a.numerator, p) - vp(a.denominator, p)
    e = 0
    while a % p == 0:
        a //= p
        e += 1
    return e


def rational_square(a, p):
    if not p:
        return a > 0
    a = R(a)
    z = a.numerator * a.denominator
    if not z:
        return False
    e = vp(z, p)
    if e & 1:
        return False
    z //= p**e
    return z % 8 == 1 if p == 2 else pow(z, (p - 1) // 2, p) == 1


def norm(v, d):
    a, b = v
    return a * a - d * b * b


def multiply(v, w, d):
    a, b = v
    c, e = w
    return a * c + d * b * e, a * e + b * c


def square_in_algebra(v, d, p):
    a, b = v
    n = norm(v, d)
    assert n and d > 0
    if not rational_square(n, p):
        return False
    if not p:
        return a > 0
    if not b:
        return rational_square(a, p) or rational_square(a * d, p)
    # If h^2=n, (a+h+b*r)^2=2(a+h)(a+b*r). Choose the sign
    # keeping a+h well separated from zero and certify that separation.
    e = vp(n, p) // 2
    m = p**8
    r = p**e * int(sqrt_mod(n // p ** (2 * e), m))
    if vp(a + r, p) > vp(a - r, p):
        r = -r
    v = vp(n - r * r, p)
    assert v > 2 * vp(2 * r, p)
    assert v - vp(2 * r, p) > vp(a + r, p) + 2 * (p == 2)
    c = 2 * (a + r)
    return rational_square(c, p) or rational_square(c * d, p)


def witness(A, B, d, s, eta, u, p, z):
    # None denotes the point at infinity. Otherwise x=z/2 on
    # y^2=x(x^2+Ax+B). z=0 uses the torsion convention.
    if z is None:
        return rational_square(eta, p) and square_in_algebra(u, d, p)
    if z:
        if not rational_square(2 * z * eta, p):
            return False
        if not rational_square(2 * z * ((z + A) ** 2 - s * s * d), p):
            return False
    elif not rational_square(B * eta, p):
        return False
    gamma = (2 * (z + A), -2 * s)
    return square_in_algebra(multiply(u, gamma, d), d, p)


def input_data(i, path=Path(".")):
    d, eta, X, Y, Z, t = INPUT[i]
    e = json.loads((path / f"lfour{i}_1.json").read_text())[0]
    A, B, S = e["A"], e["B"], e["S"]
    assert e["i"] == i and S[:2] == [0, 2] and sorted(set(S)) == S
    assert all(2 <= p < 2**64 and isprime(p) for p in S[1:])
    C = A * A - 4 * B
    s = isqrt(C // d)
    assert d > 1 and s > 0 and d * s * s == C
    assert X * X - d * Y * Y == eta * Z * Z and Z and t and gcd(X, Y, Z) == 1
    for k, n in enumerate([B * C * t, eta, d]):
        assert n
        for p in S[1:]:
            if k:
                assert n % (p * p)
            n //= p ** vp(n, p)
        assert abs(n) == 1
    return A, B, S, d, s, eta, (t * X, t * Y)


def delta(i):
    _, _, X, Y, _, t = INPUT[i]
    return t * X, -t * Y


def rational_hilbert(x, y, p):
    a, b = R(x), R(y)
    assert a and b
    return hilbert(a.numerator * a.denominator, b.numerator * b.denominator, p)


def symbol(i, A, B, p, precision=None):
    """Product over places of K above p of (A+B*r,delta).

    With finite p and precision=e the supplied rational approximations
    to both coefficients must each have absolute error valuation >=e.
    A None precision treats the inputs as exact. At the real place an
    interval calculation can instead check A-B*sqrt(d)>0 on row 12.
    """
    d, eta, *_ = INPUT[i]
    A, B = R(A), R(B)
    N = A * A - d * B * B
    assert N
    if precision is not None:
        assert p and precision + min(vp(A, p), vp(B, p)) - vp(N, p) > 2 * (p == 2)
    c, e = delta(i)
    mu = B / e
    lam = A - c * mu
    if not mu:
        return rational_hilbert(lam, eta, p)
    if not lam:
        return rational_hilbert(-mu, eta, p)
    return rational_hilbert(lam, eta, p) * rational_hilbert(N, -mu / lam, p)


def active(i, p):
    """Which components of Q_p[r] need to be evaluated under good normalization."""
    d = INPUT[i][0]
    a, b = delta(i)
    n = norm((a, b), d)
    if square_in_algebra((a, b), d, p):
        return []
    if not p:
        return [j for j in (1, -1) if (a < 0 if n > 0 else j * b < 0)]
    if not rational_square(d, p):
        return ["field"]
    # At odd split places, +1 denotes the smaller root mod p.
    # At a split dyadic place, +1 denotes the root congruent to 1 mod 4.
    r = int(sqrt_mod(d, p ** (vp(n, p) + 8)))
    if (p == 2 and r % 4 != 1) or (p != 2 and r % p > p // 2):
        r = -r
    assert vp(r * r - d, p) > 2 * vp(2 * r, p)
    assert vp(r * r - d, p) - vp(2 * r, p) > vp(n, p) + 2 * (p == 2)
    return [j for j in (1, -1) if not rational_square(a + j * b * r, p)]


def verify(i, path=Path(".")):
    A, B, S, d, s, eta, u = input_data(i, path)
    assert eta == norm(u, d) // (INPUT[i][4] * INPUT[i][5]) ** 2
    w = json.loads((path / f"eta_{i}.json").read_text())
    assert sorted(map(int, w)) == S
    report = {}
    for p in S:
        z = w[str(p)]
        assert z is None or type(z) is int
        assert witness(A, B, d, s, eta, u, p, z), (i, p)
        signs = active(i, p)
        if signs:
            report[p] = signs
    return report


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    for j in sys.argv[1:] or INPUT:
        print(j, "active places", verify(int(j)), flush=True)
