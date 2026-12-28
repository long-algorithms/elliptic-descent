"""Verify local witnesses for projections of marked 32-coverings."""

from pathlib import Path
from math import prod
from itertools import combinations_with_replacement
from load_cover import load
from jet_search import value
import json


def tower(i):
    e, o, T, K, U, J, d, s, cl, *_ = load(i)
    doc = json.load(open(f"small{i}.json"))
    return doc["forms"], doc["change"], o, T, K, U, J, d, s, cl


from jet_search import jet, reorder
from reduction_group import chart, finite
from fractions import Fraction
import importlib


def setup(i):
    m = importlib.import_module("mixed%d" % i)
    data = tower(i)
    scale = data[-1][0]
    results = json.loads(
        Path("recovery12/marked32%s.json" % ("" if i == 12 else "_16")).read_text()
    )
    constants = [tuple(map(int, x)) for x in results[str(scale)]["0"]["original"]]
    a, b, _ = m.normalize()
    expr = m.prepare(m.second(a, b))

    def evaluate(p, X, w, v, R, z):
        cv = m.balls(p, 160)

        def val(u):
            assert u.padicprec(p) >= 160
            return cv(Fraction(str(m.gp.lift(u))))

        t = m.value(scale, expr, [val(x) for x in X], val(w), val(v), val(R), val(z))
        return t.a.v, t.b.v

    return data, m.gp, evaluate, constants


def lift(data, gp, p, pt, multiple=0, n=210):
    forms, M, o, T, K, U, J, d, s, cl = data
    assert all(value(f, pt) % p == 0 for f in forms)
    order = chart(forms, p, pt)
    r, t, j, k = order
    f, g = [reorder(z, order) for z in forms]
    _, G = jet(f, g, p, p ** ((n + 2) // 3), pt[t] + p * multiple, pt[j], pt[k])
    u = [int(x) for x in G.tolist()[0]]
    err = gp(f"O({p}^{n})")
    X = [gp(sum(a * u[order.index(i)] for i, a in enumerate(row))) + err for row in M]

    def red(x):
        return gp(int(x.numerator)) / int(x.denominator)

    def form(q, j):
        return sum(
            red(a) * prod(u)
            for a, u in zip(q, combinations_with_replacement(X, j), strict=True)
        )

    def roots(u):
        if u == 0 or not gp.issquare(u):
            return []
        t = gp.sqrt(u)
        return [t, -t]

    def part(B):
        return sum(
            c * form(f, n) for n, (f, c) in enumerate(zip(B, [w * v, v, w, 1]), 1)
        )

    ev, od, top, bot, C = T
    for w in roots(form(o["f"], 2) / red(o["m"])):
        for v in roots(form(ev, 4) + w * form(od, 3)):
            u, j, A, V = part(U), part(J), part(top), part(bot) + red(C) * v * v
            if V == 0 or not roots(A / (V * s)):
                continue
            for R in roots(u * u - K * j * j):
                for z in roots((u + R) / (red(d) * V * cl[0])):
                    yield X, w, v, R, z


def square(gp, p, d, a, b):
    assert p > 2 and d % p
    if gp.kronecker(d, p) == 1:
        t = gp.sqrt(gp(d) + gp(f"O({p}^90)"))
        assert a + b * t != 0 and a - b * t != 0
        return bool(gp.issquare(a + b * t) and gp.issquare(a - b * t))
    norm = a * a - d * b * b
    assert norm != 0
    return int(gp.valuation(norm, p)) % 4 == 0 and bool(gp.issquare(norm))


def discover(env, p):
    data, gp, evaluate, constants = env
    forms, _, _, _, d, *_ = data
    B = list(finite(forms, p))
    seeds = {}
    count = 0
    for pt in B:
        for j, branch in enumerate(lift(data, gp, p, pt)):
            count += 1
            a, b = evaluate(p, *branch)
            for k, (x, y) in enumerate(constants):
                if k not in seeds and square(
                    gp, p, d, x * a + d * y * b, x * b + y * a
                ):
                    seeds[k] = (pt, j)
            if len(seeds) == len(constants):
                return count, seeds
    return count, seeds


def verify_root(gp, p, d, a, b):
    # Independent square test using the norm and a rational square root.
    norm = a * a - d * b * b
    assert norm != 0 and gp.issquare(norm)
    r = gp.sqrt(norm)
    for w in (a + r, a - r):
        if w != 0 and gp.issquare(w / 2):
            x = gp.sqrt(w / 2)
            y = b / (2 * x)
            assert x * x + d * y * y == a and 2 * x * y == b
            # The determinant of the two-variable derivative is 4*norm(x+yr).
            # Check integral strong Hensel after a simultaneous rescaling.
            h = (
                max(0, -int(gp.valuation(x, p)), -int(gp.valuation(y, p)))
                if y != 0
                else max(0, -int(gp.valuation(x, p)))
            )
            det = 4 * (x * x - d * y * y)
            assert det != 0
            slack = (
                min(
                    int(gp.padicprec(z, p))
                    for z in (x * x + d * y * y - a, 2 * x * y - b)
                )
                + 2 * h
                - 2 * (int(gp.valuation(det, p)) + 2 * h)
            )
            assert slack > 0
            return slack
    raise ValueError("no square root")


def audit(i):
    env = setup(i)
    data, gp, evaluate, constants = env
    d = data[4]
    sources = json.loads(Path(f"seeds{i}.json").read_text())
    assert len(constants) == 4
    for key, rows in sources.items():
        p = int(key)
        values = {}
        slack = []
        for (X, j), (x, y) in zip(rows, constants, strict=True):
            tag = (tuple(X), j)
            if tag not in values:
                branch = list(lift(data, gp, p, X))[j]
                values[tag] = evaluate(p, *branch)
            a, b = values[tag]
            A, B = x * a + d * y * b, x * b + y * a
            assert square(gp, p, d, A, B)
            slack.append(verify_root(gp, p, d, A, B))
        print("verified", i, p, "minimum Hensel slack", min(slack), flush=True)


if __name__ == "__main__":
    import sys

    if not __debug__:
        raise RuntimeError("enable assertions")
    audit(int(sys.argv[1]))
