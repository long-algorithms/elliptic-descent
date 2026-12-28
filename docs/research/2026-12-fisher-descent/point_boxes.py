"""Reproduce the Fisher quartic search using PARI and the independent box sieve."""

import argparse
import json
from math import gcd, isqrt
from pathlib import Path
from cypari2 import Pari
from test_box import run

p = Pari()
p.allocatemem(2**28, silent=True)
p.setrand(1)


def models():
    x, y = p("x"), p("y")
    for i in [12, 16]:
        e = p.ellinit(json.loads(Path(f"lfour{i}_1.json").read_text())[0]["curve"])
        curves, degrees = p.ellisomat(e, 2, 1)
        assert len(curves) == 2 and degrees[0, 1] == 2
        for k, m in enumerate(curves):
            E = p.ellminimalmodel(p.ellinit(m))
            if k == 0:
                assert E[:5] == e[:5]
            assert E.elltors()[0] == 2
            for j, (f, P) in enumerate(p.ell2cover(E)):
                assert f.poldegree() == 4 and p.poldisc(f) != 0
                assert p.ellisoncurve(E, p.Mod(P, y * y - f))
                c = list(map(int, p.Vec(f)))
                assert p.Pol(c) == f
                # Check both signs at infinity on the reciprocal chart.
                if c[0] >= 0 and isqrt(c[0]) ** 2 == c[0]:
                    assert k == 0 and j == 0
                    Q = p.substvec(P, [x, y], [1 / x, y / x**2])
                    for t in [-1, 1]:
                        R = p.substvec(Q, [x, y], [0, t * isqrt(c[0])])
                        assert E.ellisoncurve(R) and E.ellorder(R) == 2
                else:
                    assert k != 0 or j != 0
                yield (i, k, j), c, E, P


def pari_points(c, H):
    found = set()
    for u, v in p.hyperellratpoints(p.Pol(c), H + 1):
        a, b = int(u.numerator()), int(u.denominator())
        if max(abs(a), b) <= H:
            w = abs(v) * b * b
            assert w.denominator() == 1
            found.add((a, b, int(w)))
    return sorted(found, key=lambda z: (z[1], z[0]))


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--height", type=int, default=1000000)
    parser.add_argument(
        "--engine", choices=["both", "box", "pari", "maps"], default="both"
    )
    parser.add_argument("--row", choices=[12, 16], type=int)
    args = parser.parse_args()
    H = args.height
    assert 1 <= H <= 10**8
    entries = list(models())
    expected = json.loads(Path("quartic_boxes.json").read_text())
    assert [[*key, c] for key, c, _, _ in entries] == expected
    for (i, k, j), c, E, P in entries:
        if args.row and i != args.row:
            continue
        if args.engine == "maps":
            continue
        if args.engine in ["both", "pari"]:
            pts = pari_points(c, H)
        if args.engine in ["both", "box"]:
            q = run([(H, c)])[0]
            if args.engine == "both":
                assert q == pts
            pts = q
        print(i, k, j, pts, flush=True)
        for a, b, w in pts:
            assert b > 0 and max(abs(a), b) <= H and gcd(a, b) == 1
            assert w * w == sum(t * a ** (4 - l) * b**l for l, t in enumerate(c))
            if not w:
                raise RuntimeError("inspect map at branch point")
            for sign in [-1, 1]:
                R = p.substvec(P, [p("x"), p("y")], [p(a) / b, p(sign * w) / b**2])
                assert E.ellisoncurve(R)
                if E.ellorder(R) != 2:
                    raise RuntimeError(f"inspect point {R}")
        assert len(pts) == int(k == 1 and j == 0) and all(a == 0 for a, b, w in pts)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    main()
