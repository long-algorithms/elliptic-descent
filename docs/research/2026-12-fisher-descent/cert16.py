"""Determine a rational squareclass on X by exact reduction at good primes."""

from math import gcd, lcm, prod

from flint import nmod_mat
from sympy import isprime

from audit8 import I3, S, ij4, value
from core16 import K, coeffs, hnf, o, prim
from local7 import Fr, expand
from residue import dot, mon, rat


def rows(b):
    return [[[Fr(u[j]) for u in q] for q in b] for j in range(2)]


def coeff_index(b):
    H, d = hnf(b)
    assert int(H.det()) == 342012 * d * d
    # Independently check the index by maximal minors
    z, e = prim(coeffs(b))
    V = z + [[K * y, x] for x, y in z]
    assert (
        gcd(*(x * w - y * v for j, (x, y) in enumerate(V) for v, w in V[:j]))
        == 342012 * e * e
    )
    assert 342012 == 2**2 * 3 * 11 * 2591 and isprime(2591)
    return [-1] + S + [2591]


def sample(x, w, v, p, T, ab):
    def r(q):
        return rat(q, p)

    ev, od, top, bot, C = T
    assert any(a % p for a in x) and w % p and v % p
    assert all(not dot(o[k], mon(x), p) for k in ("F", "G"))
    assert (w * w * o["m"] - dot(o["f"], mon(x), p)) % p == 0
    assert (v * v - r(value(x, ev, ij4) + w * value(x, od, I3))) % p == 0

    def h(s):
        a, b, c, d = map(r, expand(x, p, s))
        return ((a * w + b) * v + c * w + d) % p

    a, b = h(ab[0]), h(ab[1])
    j, k = map(r, expand(x, p, bot))
    return (a * a - K * b * b) * (j * w + k + r(C) * v) * v * h(top) % p


def characters(data, b, T):
    basis = coeff_index(b)
    ab = rows(b)
    ev, od, top, bot, C = T
    d = lcm(
        o["m"],
        *(
            a.denominator
            for row in [ev, od, *top, *bot, [C], *ab[0], *ab[1]]
            for a in row
        ),
    )
    h = data["h"]
    assert h == (-1 if h < 0 else 1) * prod(p for p in basis[1:] if h % p == 0)
    A = []
    for name, (x, w, v, z) in data["chars"].items():
        p = int(name)
        assert isprime(p) and p not in basis and d % p
        assert z and sample(x, w, v, p, T, ab) == z and pow(z * h, (p - 1) // 2, p) == 1
        A.append([int(pow(q, (p - 1) // 2, p) == p - 1) for q in basis])
    assert nmod_mat(A, 2).rank() == len(basis) == 14
    print("Squareclass from 14 independent characters", h, flush=True)
