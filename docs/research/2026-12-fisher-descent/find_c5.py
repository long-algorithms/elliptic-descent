"""Produce local witnesses on F=G=0, H=m W² using affine sections."""

import json
import sys
from itertools import permutations
from pathlib import Path

from check_c5 import check
from fifth import real_label
from witnesses import P, curved, evalq, flat, section
from quadratic_descent import label, val
from search import leaves, step


def real(f, g, h, m):
    for i in [0, *[k for j in range(1, 81) for k in (j, -j)]]:
        r, _, q = section(f, g, i)
        if not q or not f[9]:
            continue
        for x in q.polrootsreal():
            l = int((x * 10**8).floor())
            a, b = P(l) / 10**8, P(l + 1) / 10**8
            if (
                P.subst(q, "x", a) * P.subst(q, "x", b) < 0
                and P.subst(r, "x", a) * P.subst(r, "x", b) > 0
                and real_label([i, l, l + 1], f, g, h) == int(m < 0)
            ):
                return [i, l, l + 1]
    raise ValueError("No real witness")


def lift(f, g, x, p, n):
    from itertools import combinations

    from audit import ij

    x = list(x)

    def grad(q):
        a = [0] * 4
        for (i, j), v in zip(ij, q):
            a[i] += v * x[j]
            a[j] += v * x[i]
        return a

    while True:
        u, v = grad(f), grad(g)
        i, j = min(
            combinations(range(4), 2),
            key=lambda z: val(u[z[0]] * v[z[1]] - v[z[0]] * u[z[1]], p),
        )
        det = u[i] * v[j] - v[i] * u[j]
        e = val(det, p)
        a, b = evalq(f, x), evalq(g, x)
        r = min(val(a, p), val(b, p))
        assert r > 2 * e
        if r >= n:
            return [t % p**n for t in x]
        m = p ** min(2 * (r - e), n)
        inv = pow(det // p**e, -1, m)
        x[i] = (x[i] + ((b * u[j] - a * v[j]) // p**e) * inv) % m
        x[j] = (x[j] + ((a * v[i] - b * u[i]) // p**e) * inv) % m


def candidates(f, g, p, n, ws):
    yield lift(f, g, ws, p, n)
    F, G = curved(f), curved(g)

    def matrices():
        yield F, G, P.matid(4)
        for T in leaves(F, G, p):
            if T != P.matid(4):
                yield *step(F, G, T), T

    for A, B, T in matrices():
        for perm in permutations(range(4)):
            U = P.matconcat([P.matid(4)[i] for i in perm])
            a, b = [flat(U.mattranspose() * Q * U).python() for Q in (A, B)]
            if not a[9]:
                continue
            for i in range(7):
                r, s, q = section(a, b, i)
                if not q:
                    continue
                if q.poldegree() < 1:
                    continue
                q = q / q.content()
                if len(q.polrootsmod(p)) == 0 and int(q.pollead()) % p:
                    continue
                for x in q.polrootspadic(p, n + 24):
                    y = P.subst(r, "x", x)
                    if not y:
                        continue
                    z = T * U * P([y, i * y, y * x, P.subst(s, "x", x)]).Col()
                    e = min(int(u.valuation(p)) for u in z if u)
                    w = [int((u / (P(p) ** e)).lift()) % p**n for u in z]
                    if not any(u % p for u in w):
                        continue
                    if evalq(f, w) % p**n or evalq(g, w) % p**n:
                        continue
                    yield w


def finite(f, g, h, m, p, n, ws):
    for x in candidates(f, g, p, n, ws):
        y = evalq(h, x)
        if not y or label(y, p) != label(m, p) or val(y, p) + 8 > n:
            continue
        assert any(t % p for t in x)
        a = P(y) / m
        e = int(a.valuation(p)) // 2
        assert e >= 0
        u = a / (P(p) ** (2 * e))
        w = (u + P(f"O({p}^{n})")).sqrt().lift() * P(p) ** e
        assert (w * w - a).valuation(p) >= n + 2 * e - 1
        return [x, [int(w.numerator()), int(w.denominator())]]
    raise ValueError(("No local point", p))


def run(i, j=1, k=None, n=135):
    E, _, _, lift, info = json.loads(Path(f"lfour{i}_{j}.json").read_text())
    if k is None:
        k = info["classes"].index(
            json.loads(Path(f"dlfour{i}_{j}.json").read_text())["m"]
        )
    f, g, h, m = lift["F"], lift["G"], info["form"], info["classes"][k]
    w = {"0": real(f, g, h, m)}
    print(i, j, k, m, "real", w["0"], flush=True)
    for p in E["S"][1:]:
        print(p, end=" ", flush=True)
        w[str(p)] = finite(
            f, g, h, m, p, max(n, 256) if p == 2 and i == 12 else n, info["ws"][str(p)]
        )
    check(f, g, h, m, E["S"], w)
    with open(f"c5_{i}.json", "w") as out:
        json.dump(w, out)
    assert len(w) == len(E["S"])
    print("success", flush=True)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    P.allocatemem(256000000, silent=True)
    run(*map(int, sys.argv[1:]))
