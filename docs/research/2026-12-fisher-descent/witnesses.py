"""Produce Hensel and real sign witnesses on the final models directly."""

from itertools import permutations

from descent import primes
from search import P, curved, entries, flat, json, leaves, product, step


def evalq(c, v):
    x, y, z, w = v
    return (
        c[0] * x * x
        + c[1] * x * y
        + c[2] * x * z
        + c[3] * x * w
        + c[4] * y * y
        + c[5] * y * z
        + c[6] * y * w
        + c[7] * z * z
        + c[8] * z * w
        + c[9] * w * w
    )


def section(c, d, i):
    # eliminate w; degree at most four in u
    u = P("x")
    a, b, e = c[9], c[3] + c[6] * i + c[8] * u, evalq(c, [1, i, u, 0])
    A, B, E = d[9], d[3] + d[6] * i + d[8] * u, evalq(d, [1, i, u, 0])
    r, s = a * B - A * b, A * e - a * E
    return r, s, a * s * s + b * r * s + e * r * r


def smooth(F, G, v, p):
    w = P(v).Col()
    a = (2 * F * w).python()
    b = (2 * G * w).python()
    return any((a[i] * b[j] - a[j] * b[i]) % p for i in range(4) for j in range(i))


def residual(F, G, p, need=False):
    c, d = flat(F).python(), flat(G).python()
    if p < 17:
        for j in range(4):
            for t in product(range(p), repeat=3 - j):
                v = [0] * j + [1] + list(t)
                if evalq(c, v) % p == evalq(d, v) % p == 0 and (
                    not need or smooth(F, G, v, p)
                ):
                    yield v
        return
    for perm in permutations(range(4)):
        U = P.matconcat([P.matid(4)[r] for r in perm])
        c, d = [flat(U.mattranspose() * Q * U).python() for Q in (F, G)]
        if not c[9] % p:
            continue
        for i in range(12):
            r, s, f = section(c, d, i)
            if f == 0 or f.content() % p == 0:
                continue
            for x in f.polrootsmod(p):
                X = int(x.lift())
                y = P.subst(r, "x", X)
                if y % p == 0:
                    continue
                Y = int(P.subst(s, "x", X)) * pow(int(y), -1, p) % p
                v = [1, i, X, Y]
                assert evalq(c, v) % p == evalq(d, v) % p == 0
                w = (U * P(v).Col()).python()
                if smooth(F, G, w, p):
                    yield w


def lift(f, g, v, p, n):
    w = P(v).Col()
    m = p
    for _ in range(n):
        mat = P.matconcat([2 * f * w, 2 * g * w]).mattranspose()
        rhs = -P([int((w.mattranspose() * z * w)[0]) // m for z in [f, g]]).Col()
        z = (mat * P.Mod(1, p)).matinverseimage(rhs * P.Mod(1, p)).lift()
        w += m * z
        m *= p
    return w


def finite(F, G, p, via_leaves=None):
    def visit(f, g, V, d):
        v = next(residual(f, g, p, True), None)
        if v:
            e = int(V.matdet().valuation(p))
            W = V * lift(f, g, v, p, 2 * e + 4)
            z = int(W.content().valuation(p))
            W = W / (p**z)
            a, b = (2 * F * W).python(), (2 * G * W).python()
            l = min(
                int(P(a[i] * b[j] - a[j] * b[i]).valuation(p))
                for i in range(4)
                for j in range(i)
                if a[i] * b[j] != a[j] * b[i]
            )
            ans = [int(q) % p ** (2 * l + 1) for q in W]
            if all(
                evalq(flat(M).python(), ans) % p ** (2 * l + 1) == 0 for M in (F, G)
            ):
                return ans
            W = V * lift(f, g, v, p, 2 * (l + z) + 4)
            return [int(q) // (p**z) % p ** (2 * l + 1) for q in W]
        if d and p < 17:
            for v in residual(f, g, p):
                j = v.index(1)
                T = P.matconcat(
                    [P(v).Col() if i == j else p * P.matid(4)[i] for i in range(4)]
                )
                if int((V * T).content()) % p:
                    z = visit(*step(f, g, T), V * T, d - 1)
                    if z:
                        return z

    if via_leaves is None:
        via_leaves = p in [23, 31, 163, 2801, 5059]
    if via_leaves:
        for V in leaves(F, G, p):
            z = visit(*step(F, G, V), V, 0)
            if z:
                return z
    else:
        z = visit(F, G, P.matid(4), 5)
        if z:
            return z
    raise ValueError(("no finite witness", p))


def real(c, d):
    for i in [0, 1, -1, 2, -2, 3, -3, 4, -4, 5, -5, 10, -10]:
        r, s, f = section(c, d, i)
        if not f or not c[9]:
            continue
        for x in f.polrootsreal():
            a = int((x * 10**8).floor())
            b = a + 1
            if (
                P.subst(f, "x", P(a) / 10**8) * P.subst(f, "x", P(b) / 10**8) < 0
                and P.subst(r, "x", P(a) / 10**8) * P.subst(r, "x", P(b) / 10**8) > 0
            ):
                return [i, a, b]
    raise ValueError("no real witness")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions are required")
    info = []
    for n, (_, j, k, Z) in enumerate(entries(1)):
        F, G = curved(Z["F"]), curved(Z["G"])
        print(n, k, flush=True)
        data = {0: real(Z["F"], Z["G"])}
        for p in primes(F, G):
            data[p] = finite(F, G, p)
        info.append(data)
    with open("local.json", "w") as out:
        json.dump(info, out)
