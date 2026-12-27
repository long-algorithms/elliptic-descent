"""Check exact sign brackets for the real parameter; enclose all other coordinates using Arb."""

import json
import sys
from fractions import Fraction as Q
from pathlib import Path

from flint import arb, ctx

from check8 import form, rat
from load_cover import load


def verify(i, src=Path("."), path=Path("."), cache=None, decoded=None):
    doc = json.loads((path / f"real8_{i}.json").read_text())
    _e, o, T, K, U, J, d, s, classes, _pts, inf0 = (
        load(i, src, cache) if decoded is None else decoded
    )
    assert doc["row"] == i and set(doc["branches"]) == set(map(str, classes))
    j, l, h, sw, sv = inf0
    lo, hi = map(rat, doc["parameter"])
    assert Q(l, 10**8) <= lo < hi <= Q(h, 10**8)
    F, G = o["F"], o["G"]
    assert F[9]

    def coords(t):
        B, E = [q[3] + j * q[6] + q[8] * t for q in [F, G]]
        c, h = [form(q, [1, j, t, 0], 2) for q in [F, G]]
        x = F[9] * E - G[9] * B
        return [x, j * x, t * x, G[9] * c - F[9] * h]

    assert form(F, coords(lo), 2) * form(F, coords(hi), 2) < 0
    assert coords(lo)[0] * coords(hi)[0] > 0

    # A G - D F vanishes on coords(t) identically by construction.
    def cv(x):
        x = Q(x)
        return arb(x.numerator) / x.denominator

    def enclosed(bounds, x):
        a, b = map(rat, bounds)
        assert a < b and (b - a) * (1 << 650) <= max(abs(a), abs(b), 1)
        assert cv(a) < x < cv(b)
        return x

    with ctx.workprec(4096):
        y = cv(lo).union(cv(hi))
        X = [enclosed(box, x) for box, x in zip(doc["X"], coords(y), strict=True)]

        def poly(q, j):
            return form([cv(x) for x in q], X, j)

        ev, od, top, bot, C = T
        w = enclosed(doc["w"], sw * (poly(o["f"], 2) / o["m"]).sqrt())
        v = enclosed(doc["v"], sv * (poly(ev, 4) + w * poly(od, 3)).sqrt())

        def part(qs):
            return sum(
                poly(q, j + 1) * u for j, (q, u) in enumerate(zip(qs, (w * v, v, w, 1)))
            )

        A, V = part(top), part(bot) + cv(C) * v * v
        assert A * V * s > 0
        u, j0 = part(U), part(J)
        rho = (u * u - K * j0 * j0).sqrt()
        assert rho > 0
        for t in classes:
            count = 0
            signs = set()
            for b in doc["branches"][str(t)]:
                sign = 1 if rat(b["R"][0]) > 0 else -1
                assert sign not in signs
                signs.add(sign)
                R = enclosed(b["R"], sign * rho)
                z = ((u + R) / (cv(d) * V * t)).sqrt()
                assert z > 0 and len(b["z"]) == 2
                enclosed(b["z"][0], z)
                enclosed(b["z"][1], -z)
                count += 2
            assert count >= 2
            for sign in {-1, 1} - signs:
                assert (u + sign * rho) / (cv(d) * V * t) < 0
            print(i, t, "real branches verified", count, flush=True)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    for i in map(int, sys.argv[1:]):
        verify(i)
