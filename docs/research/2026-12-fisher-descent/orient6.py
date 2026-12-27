"""Orient the quadratic sixth-stage function by translation at 3.

Run python orient6.py 12 16 in the directory of numbered certificates.
"""

import json
import sys
from fractions import Fraction as Q
from math import isqrt
from pathlib import Path

from check8 import certify
from check_seven import pieces, vp
from load_cover import load
from orientation import identify
from read8 import finite_points


def evaluate(point, sign, T, U, J, p):
    X, w, v = point.X, point.w, sign * point.v
    e = point.precision
    _, _, _, bot, C = T
    u, eu = pieces(U, X, w, v, e, p)
    j, ej = pieces(J, X, w, v, e, p)
    V, eV = pieces(bot, X, w, v, e, p)
    V += C * v * v
    eV = min(eV, vp(C, p) + e + min(e, vp(v, p)))
    a = vp(V, p)
    assert a < eV
    E = min(eu - a, ej - a, eV + min(vp(u, p), vp(j, p)) - 2 * a)
    return (u / V, j / V), E


def split(v, d, p, e):
    """Both Q_3 square classes, in order r=1 mod 3 and r=-1 mod 3."""
    assert p == 3 and d % p == 1
    r = 1
    m = p
    for _ in range(8):
        m *= m
        r = (r - (r * r - d) * pow(2 * r, -1, m)) % m
    assert r % p == 1 and (r * r - d) % m == 0
    a, b = v

    def component(x):
        c = a + b * x
        n = vp(c, p)
        margin = min(e, vp(b, p) + vp(m, p)) - n
        assert margin > 0
        y = c / (Q(p) ** n)
        return (n, int(y.numerator * pow(y.denominator, -1, p) % p))

    return [component(r), component(-r)]


def code(values):
    return tuple((n % 2) + 2 * (h == 2) for n, h in values)


def audit(i, src=Path("."), path=Path("."), decoded=None):
    p = 3
    e, o, T, d, U, J, c, s, classes, prior, _ = (
        load(i, src) if decoded is None else decoded
    )
    table = json.loads((path / f"adic8_{i}.json").read_text())
    q = table["finite"][str(p)]
    report = certify(p, q, prior[str(p)], o, T, d, U, J, c, s, classes)
    point = next(finite_points(i, p, classes[0], path, deep=False))
    assert point.precision == min(
        *report["base"], *[report["classes"][str(classes[0])][0][k] for k in ("R", "z")]
    )
    a, ea = evaluate(point, 1, T, U, J, p)
    b, eb = evaluate(point, -1, T, U, J, p)
    x, y = split(a, d, p, ea), split(b, d, p, eb)
    A, B = e["A"], e["B"]
    h = isqrt((A * A - 4 * B) // d)
    assert h > 0 and h * h * d == A * A - 4 * B
    tests = {
        "O": (1, 0),
        "T": (B, 0),
        "T2": (Q(A, 2), Q(-h, 2)),
        "T3": (Q(A, 2), Q(h, 2)),
    }
    options = {code(split(c, d, p, float("inf"))): name for name, c in tests.items()}
    assert len(options) == 4
    result = options[tuple(g ^ h for g, h in zip(code(x), code(y), strict=True))]
    assert result == "T3"
    assert identify(i, a, b, p=p, precision=(ea, eb), path=src) == result
    # Conjugating the section must exchange the two nonsymmetric labels.
    assert (
        identify(i, (a[0], -a[1]), (b[0], -b[1]), p=p, precision=(ea, eb), path=src)
        == "T2"
    )
    print(
        i,
        "f(P)",
        x,
        ea,
        "f(P+T)",
        y,
        eb,
        "targets",
        options,
        "class",
        result,
        flush=True,
    )
    return result


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    for i in map(int, sys.argv[1:] or [12, 16]):
        audit(i)
