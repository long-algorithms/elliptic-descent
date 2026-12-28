"""Adversarial checks plus direct split-field evaluations on the seventh curve."""

from copy import deepcopy
from fractions import Fraction as F
from itertools import combinations_with_replacement
from math import prod

from sympy import primerange, sqrt_mod
from pencil9 import read
from check_norm16 import half_coefficients
import star16 as sc


def bad(doc):
    tests = [("multiplier", 0, 0), ("c", 0), ("W", 2, 0, 1), ("W", 1, 1, 0)]
    for path in tests:
        x = deepcopy(doc)
        a = x
        for i in path[:-1]:
            a = a[i]
        a[path[-1]] = str(1 + F(a[path[-1]]))
        yield x
    x = deepcopy(doc)
    for w in x["W"]:
        w[1] = [str(-F(q)) for q in w[1]]
    yield x


def split(p, t, h, e, doc, ab):
    def red(x):
        y = F(*x) if type(x) == list else F(x)
        return y.numerator * pow(y.denominator, -1, p) % p

    def l(row):
        return (red(row[0]) + t * red(row[1])) % p

    def ext(row, tau):
        return (l(row[0]) + tau * l(row[1])) % p

    def mul(u, v):
        return sum(a * b for a, b in zip(u, v, strict=True)) % p

    def mons(X, n):
        return [prod(w) % p for w in combinations_with_replacement(X, n)]

    def inv(x):
        return pow(x, -1, p)

    o = read("dlfour16_1")
    co = read("comp7_16")
    lift = read("lift7_16")
    beta = read("beta_16")
    C = red(beta[2])
    c6 = C * C * inv(red(beta[0]) ** 2 - sc.k * red(beta[1]) ** 2) % p
    scale = red(str(sc.contents()))
    q1, q2 = o["F"], o["G"]

    def points():
        for i in range(p):
            for x in range(p):
                # Eliminate the square term in the last coordinate.
                X = [1, i, x, 0]
                u, v = [mul(row, mons(X, 2)) for row in (q1, q2)]
                a, b = [mul([row[3], row[6], row[8]], X[:3]) for row in (q1, q2)]
                d = a * q2[9] - b * q1[9]
                if d % p == 0:
                    continue
                X[-1] = (v * q1[9] - u * q2[9]) * inv(d) % p
                if not any(mul(row, mons(X, 2)) for row in (q1, q2)):
                    yield X

    lines = read("line_16_1")
    mat = read("pair9_16_1")[0]
    for X in points():
        P2 = mons(X, 2)
        w2 = mul(o["f"], P2) * inv(o["m"]) % p
        if not w2:
            continue
        for w in sqrt_mod(w2, p, all_roots=True):
            yprod = [mul([red(q) for q in row], P2) for row in zip(*co["transfer"])]

            def pair(i, j):
                return yprod[
                    list(combinations_with_replacement(range(4), 2)).index(
                        tuple(sorted([i, j]))
                    )
                ]

            Y = [
                sum(red(q) * pair(i, j) for j, q in enumerate(co["l0"])) * inv(w) % p
                for i in range(4)
            ]
            assert mons(Y, 2) == yprod
            m, A, B = [
                [[red(q) for q in z] for z in ab[key]] for key in ("m", "A", "B")
            ]

            def at(row, r):
                return mul([mul(z, [1, t, r, t * r]) for z in row], X + Y)

            m0 = at(m, e)
            P = (
                prod(
                    (
                        mul([(red(q[0]) + s * red(q[1])) % p for q in o["cross"]], P2)
                        + w * mul([(red(q[0]) + s * red(q[1])) % p for q in o["L"]], X)
                    )
                    for s in (t, -t)
                )
                % p
            )
            J = mul(list(map(red, lift["A"])), mons(X, 4)) + w * mul(
                list(map(red, lift["B"])), mons(X, 3)
            )

            def companion(s):
                line = [(red(a) + s * red(b)) % p for a, b in lines]
                W = [ext(v, s) for v in doc["W"]]
                vals = [
                    mul([(red(a) + s * red(b)) % p for a, b in row], Y + X)
                    for row in mat
                ]
                indices = list(combinations_with_replacement(range(4), 2))

                def bil(x, y):
                    return (
                        sum(
                            x[i] * y[j] * vals[indices.index(tuple(sorted((i, j))))]
                            for i in range(4)
                            for j in range(4)
                        )
                        % p
                    )

                return bil(line, line), bil(W, line)

            m1, V = companion(h)
            m1c, Vc = companion(-h)
            for v in sqrt_mod(P * inv(c6) % p, p, all_roots=True):
                if not v:
                    continue
                n0 = 2 * C * v * inv(w) % p
                n1 = 2 * red(lift["mu"][2]) * J * inv(v * w) % p
                if not (m0 * n0 * m1 * n1 * (m0 + n0) * (m1 + n1)) % p:
                    continue
                assert m1 * m1c % p == n1 * n1 % p
                u2 = (m1 + n1) ** 2 * inv(m1) * m0 * inv((m0 + n0) ** 2 * scale) % p
                if not sqrt_mod(u2, p, all_roots=True):
                    continue

                def first(s):
                    return (at(A, s) + m0 * at(B, s) * inv(n0)) * inv(m0 + n0) % p

                a, b = [first(z) * ext(doc["multiplier"], z) % p for z in (e, -e)]
                R = (V - m1 * Vc * inv(n1)) * inv(h * (m1 + n1)) % p
                Rc = (Vc - m1c * V * inv(n1)) * inv(-h * (m1c + n1)) % p
                assert R == Rc
                assert (a * b - (sc.j * R) ** 2 * u2) % p == 0
                if a * b * R % p:
                    return X, w, v
    return None


def run():
    doc = read("star_16")
    saved = sc.first()
    sc.first = lambda: saved
    assert sc.check(doc)
    rejected = 0
    for corrupted in bad(doc):
        try:
            sc.check(corrupted)
        except AssertionError:
            rejected += 1
        else:
            raise AssertionError("mutation accepted")
    m = sc.r["mu"]
    original = m[2]
    m[2] = str(-F(original))
    try:
        sc.check(doc)
    except AssertionError as z:
        assert str(z) == "odd"
        rejected += 1
    finally:
        m[2] = original
    assert rejected == 6
    print("Rejected", rejected, "mutations")
    data = half_coefficients()
    count = 0
    for p in primerange(101, 2000):
        for t in sqrt_mod(sc.k, p, all_roots=True)[:1]:
            for h in sqrt_mod(sc.j, p, all_roots=True)[:1]:

                def rv(a):
                    return int(a.numerator) * pow(int(a.denominator), -1, p) % p

                if not int(sc.delta.a.denominator * sc.delta.b.denominator) % p:
                    continue
                d = (rv(sc.delta.a) + t * rv(sc.delta.b)) % p
                if not d:
                    continue
                for e in sqrt_mod(d, p, all_roots=True)[:1]:
                    try:
                        v = split(p, t, h, e, doc, data)
                    except ValueError as exc:
                        if "not invertible" not in str(exc):
                            raise
                        continue
                    if v:
                        print(p, t, h, e, v, flush=True)
                        count += 1
                        if count == 3:
                            return
    raise AssertionError("missing split checks")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    run()
