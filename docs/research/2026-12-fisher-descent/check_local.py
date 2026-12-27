"""Verify a fifth covering's local points and evaluate the next pushout.

Use python check_local.py dlfour3_1.json [...] with matching c5_3.json,
lfour3_1.json, and curves10.json in the input directory. 0 denotes infinity.
At the real place choose w>0 for the displayed homogeneous coordinates.

Outside S the preceding determinant and primitivity tests give a smooth
model C4 with a horizontal even divisor of f and no vertical component.
Since m is a unit, normalizing w^2=f/m gives an étale degree-two cover
of this model. The nontrivial geometric 2-torsion class specializes
injectively at these odd good primes, so the special fibre is geometrically
integral. The quotient by F,G has constant graded ranks by the complete
intersection property. Thus the integral quotient lattice used for content
in check_five reduces to the corresponding quotient on the special fibre.
The assertion on the two projected contents says that ev and od are
integral in that lattice and at least one remains nonzero there at each
prime. Since 1,w are independent over the special-fibre function field,
ev+w od has valuation zero at its generic point. All horizontal orders
are even by the geometric test, so after locally removing squares the
pushout is a unit. Every omitted Hilbert factor is therefore +1. The
smooth genus-one models have points by the Hasse bound and Hensel.

A nontrivial product against eta in the first Selmer group obstructs the
displayed fifth covering from lifting. For a statement about the induced
pairing on the fifth filtration term one must establish membership of
eta there separately.
"""

import json
import sys
from fractions import Fraction as R
from itertools import combinations
from math import prod
from pathlib import Path

import sympy as sp

import check_five as five
import check_four as four

ETA = {
    3: 3545,
    12: -6571815,
    13: 38665,
    15: 90944158953466,
    16: 26093989,
    22: 16672721730,
}


def value(q, x, degree):
    return sum(
        a * prod(x[i] for i in mon)
        for a, mon in zip(q, four.indices[degree], strict=True)
    )


def real(o, witness, ev, od):
    f, g, h, m = (o[k] for k in ["F", "G", "f", "m"])
    X = four.X
    t, l, u = witness
    a, b = sp.Rational(l, 10**8), sp.Rational(u, 10**8)
    assert a < b and f[9]

    def parts(q):
        return q[9], q[3] + q[6] * t + q[8] * X, four.value(q, [1, t, X, 0])

    A, B, C = parts(f)
    U, V, W = parts(g)
    r = A * V - U * B
    x = [r, t * r, X * r, U * C - A * W]

    def poly(expr):
        return sp.Poly(expr, X, domain=sp.QQ)

    P, Q, H = [poly(four.value(row, x)) for row in (f, g, h)]
    assert A * Q - U * P == 0 and P.eval(a) * P.eval(b) < 0
    assert r.subs(X, a) * r.subs(X, b) > 0
    T = H.mul_ground(sp.Rational(1, m))
    E = poly(value(ev, x, 4))
    O = poly(value(od, x, 3))
    N = E**2 - T * O**2

    # Work modulo P, since only signs at a root of P are needed. Clear
    # positive denominators and enclose each value by integer Horner
    # arithmetic on an interval with common denominator q.
    def reduced(z):
        scale, v = z.rem(P).clear_denoms(convert=True)
        assert scale > 0
        return tuple(map(int, v.all_coeffs()))

    T, E, O, N = map(reduced, (T, E, O, N))

    def sign(z, lo, hi, q):
        low = high = z[0]
        den = 1
        for u in z[1:]:
            den *= q
            terms = (lo * low, lo * high, hi * low, hi * high)
            low, high = min(terms) + u * den, max(terms) + u * den
        if low > 0:
            return 1
        if high < 0:
            return -1
        return 0

    for _ in range(4096):
        q = int(sp.ilcm(a.q, b.q))
        args = int(a * q), int(b * q), q
        if sign(T, *args) == 1:
            ns = sign(N, *args)
            if ns == 1 and sign(E, *args):
                return sign(E, *args)
            if ns == -1 and sign(O, *args):
                return sign(O, *args)
        mid = (a + b) / 2
        if not P.eval(mid):
            a = b = mid
        elif P.eval(mid) * P.eval(a) < 0:
            b = mid
        else:
            a = mid
    raise ArithmeticError("No real sign certificate")


def finite(o, witness, ev, od, p):
    f, g, h, m = (o[k] for k in ["F", "G", "f", "m"])
    x, pair = witness
    assert len(x) == 4 and any(z % p for z in x)
    assert all(type(z) is int for z in x + pair)
    assert pair[1] == 1
    w = pair[0]
    a, b = [four.mat(q) * sp.Matrix(x) for q in (f, g)]

    def v(y):
        y = R(y)
        return four.v(y.numerator, p) - four.v(y.denominator, p)

    # Hensel directly on three simultaneous polynomials. Choose the w
    # column and two x columns, freezing the two remaining coordinates.
    d = v(2 * m * w) + min(
        v(int(a[i] * b[j] - a[j] * b[i])) for i, j in combinations(range(4), 2)
    )
    n = min(v(four.value(f, x)), v(four.value(g, x)), v(four.value(h, x) - m * w * w))
    assert n > 2 * d
    z = value(ev, x, 4) + w * value(od, x, 3)
    # Corrections are in p^(n-d). The minimum coefficient valuation
    # controls changes in g even with denominators in its representative.
    assert z and n - d + min(v(c) for c in ev + od) > v(z) + 2 * (p == 2), p
    return z.numerator * z.denominator


def local(o, witness, ev, od, places, eta):
    assert sorted(map(int, witness)) == places
    assert four.supported(eta * o["m"], places[1:])
    vals = {0: real(o, witness["0"], ev, od)}
    vals.update((p, finite(o, witness[str(p)], ev, od, p)) for p in places[1:])
    neg = [p for p in places if four.hilbert(vals[p], eta, p) < 0]
    return vals, neg


def audit(path):
    ev, od, _ = five.audit(path)
    o = json.loads(path.read_text())
    e = json.loads(path.with_name(path.name[1:]).read_text())[0]
    row = e["i"]
    eta = ETA[row]
    S = e["S"]
    wit = json.loads(
        path.with_name(
            "c5_13_7.json" if path.name == "dlfour13_7.json" else f"c5_{row}.json"
        ).read_text()
    )
    vals, neg = local(o, wit, ev, od, S, eta)
    # C5 has Jacobian E'. A local lift has scale in the evaluated
    # coset of the E' Kummer image. Its quotient is E with x rescaled
    # by 4, so the opposite square classes are precisely U_1.
    A, B = e["A"], e["B"]
    V, U, scales = four.local_classes(-2 * A, A * A - 4 * B, S, vals)
    assert eta in U

    def obstructs(b):
        return sum(four.hilbert(vals[p], b, p) < 0 for p in S) % 2

    assert bool(scales) == all(not obstructs(b) for b in U)
    if scales:
        assert len(scales) == len(V)
    print(
        path.name,
        "fifth scale",
        o["m"],
        "eta",
        eta,
        "real sign",
        vals[0],
        "negative places",
        neg,
        "product",
        (-1) ** len(neg),
        "sixth scales",
        sorted(scales, key=lambda x: (abs(x), x)),
        flush=True,
    )
    return vals, neg, scales


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    for p in sys.argv[1:] or ["dlfour3_1.json"]:
        audit(Path(p))
