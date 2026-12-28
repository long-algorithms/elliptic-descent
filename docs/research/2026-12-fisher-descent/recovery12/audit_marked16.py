"""Independent square tests for the Fisher 16 lift outputs. Standard Python."""

import json
from pathlib import Path
from math import isqrt
from itertools import product

here = Path(__file__).resolve().parent


def read(name):
    return json.loads((here / name).read_text())


cert = read("lift16.json")
A, B, d, s = (int(cert["curve"][k]) for k in ("A", "B", "d", "s"))
assert A * A - 4 * B == s * s * d and d % 8 == 1


def mul(g, h):
    a, b = g
    x, y = h
    return (a * x + d * b * y, a * y + b * x)


def norm(g):
    a, b = g
    return a * a - d * b * b


def v(x, p):
    assert x and p > 1
    i = 0
    while x % p == 0:
        x //= p
        i += 1
    return i


def compact(p, g):
    if not p:
        return list(g)
    # Discard digits only after the quotient error lies in 1+p^k O_K.
    k = v(norm(g), p) + (3 if p == 2 else 1)
    return [t % p**k for t in g]


def qlocal(p, t):
    if not p:
        return t > 0
    k = v(t, p)
    u = t // p**k
    return k % 2 == 0 and (u % 8 == 1 if p == 2 else pow(u, (p - 1) // 2, p) == 1)


def local(p, g):
    a, b = g
    n = norm(g)
    assert n
    if p == 0:
        return a > 0 and n > 0
    k = v(n, p)
    if k % 2:
        return False
    if p == 2:
        r = 1
        for j in range(3, k + 3):
            if (r * r - d) % (2 ** (j + 1)):
                r += 2 ** (j - 1)
        assert (r * r - d) % (2 ** (k + 3)) == 0
        return qlocal(2, a + r * b) and qlocal(2, a - r * b)
    if d % p == 0:
        # Divide by a square of a uniformizer, keeping its unit factor.
        # Multiplication by the conjugate to power k is equivalent up
        # to a square. Then p^k (also square) makes the result a unit.
        h = (0, -1)
        assert v(norm(h), p) == 1
        for _ in range(k):
            a, b = mul((a, b), h)
            assert a % p == b % p == 0
            a, b = a // p, b // p
        assert norm((a, b)) % p
        return pow(a, (p - 1) // 2, p) == 1
    if pow(d, (p - 1) // 2, p) != 1:
        return k % 4 == 0 and qlocal(p, n)
    # Split. Each order is bounded by k. Lift one root by Newton.
    r = splitroot[p]
    m = p ** (k + 1)
    for _ in range(k.bit_length()):
        r = (r - (r * r - d) * pow(2 * r, -1, m)) % m
    assert (r * r - d) % m == 0
    return qlocal(p, a + r * b) and qlocal(p, a - r * b)


splitroot = {
    p: next(t for t in range(p) if (t * t - d) % p == 0)
    for p in cert["places"]
    if p > 2 and pow(d, (p - 1) // 2, p) == 1
}


def basis(p):
    out = [(1, 0)]
    for z in map(int, cert["probes"][str(p)]):
        assert z == 0 or qlocal(p, 2 * z * ((z + A) ** 2 - d * s * s))
        h = (2 * (z + A), -2 * s)
        out += [mul(g, h) for g in out]
    assert len(out) == (8 if p == 2 else 4 if p in splitroot else 2)
    assert sum(local(p, t) for t in out) == 1
    return out


def rational_square(x):
    return x >= 0 and isqrt(x) ** 2 == x


def global_sq(g):
    a, b = g
    n = norm(g)
    if not rational_square(n):
        return False
    # Twice the two rational coefficients of a square root must be integers.
    for t in {isqrt(n), -isqrt(n)}:
        if (
            rational_square(2 * (a + t))
            and (2 * (a - t)) % d == 0
            and rational_square(2 * (a - t) // d)
        ):
            return True
    return False


def same(g, h):
    w = mul(g, h)
    return global_sq(w) or global_sq(mul(w, (2 * A, -2 * s)))


def check(marked, rows):
    assert set(marked) == set(rows) == {"-885182163", "-56762698443"}
    spaces = {str(p): basis(p) for p in cert["places"]}
    tests = 0
    for scale, records in marked.items():
        branches = rows[scale]
        assert set(branches) == set(spaces) and all(branches.values())
        assert sum(map(len, branches.values())) == 50 and len(branches["0"]) == 4
        assert set(records) == {"0", "1"}
        groups = []
        for record in records.values():
            classes = [tuple(map(int, c)) for c in record["original"]]
            assert len(classes) == 4 and record["obs"] == [0] * 3
            for i, g in enumerate(classes):
                assert norm(g) and not any(same(g, h) for h in classes[:i])
                for p, points in branches.items():
                    for t in points:
                        w = mul(g, t)
                        assert sum(local(int(p), mul(w, h)) for h in spaces[p]) == 1, (
                            scale,
                            i,
                            p,
                        )
                        tests += 1
            groups.append(classes)
        assert all(sum(same(g, h) for h in groups[1]) == 1 for g in groups[0])
    assert tests == 800
    return tests


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    print(
        check(read("marked32_16.json"), read("branches32_16.json")),
        "local memberships verified",
    )
