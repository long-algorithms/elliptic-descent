"""Search all primitive projective points in a specified box on each lift."""

import json
import sys
from itertools import product
from math import isqrt, prod

from descent import P, block, change, curved, det, flat, ker, step
from quadratic_descent import val


def constraint(F, G, p):
    H = det(2 * F, 2 * G)
    if not H:
        raise ValueError("singular pencil")
    h = H / (p ** val(int(H.content()), p))
    L = [int(z.lift()) * F + G for z in h.polrootsmod(p)] + [F]
    options = []
    for M in L:
        Z = 2 * M * P.Mod(1, p)
        r = Z.matrank()
        if r not in (1, 2):
            continue
        if r == 1:
            options.append([ker(Z, p)])
            continue
        if p == 2:
            continue
        for i in range(4):
            A = Z[i, i]
            u = Z[i]
            if not A:
                continue
            j = next(j for j in range(4) if u[j] ** 2 - A * Z[j, j])
            c = u[j] ** 2 - A * Z[j, j]
            if c.issquare():
                d = c.sqrt()
                v = A * Z[j] - u[j] * u
                options.append(
                    [ker((v + s * d * u).mattranspose(), p) for s in (1, -1)]
                )
            else:
                options.append([ker(Z, p)])
            break
        else:
            j = next(j for j in range(4) if Z[j] != Z[j] * 0)
            i = next(i for i in range(4) if Z[i, j])
            options.append([ker(Z[k].mattranspose(), p) for k in [i, j]])
    if not options:
        return []
    Hs = []
    for sub in product(*options):
        B = P.matid(4)
        for V in sub:
            eq = ker(V.mattranspose(), p).mattranspose()
            B = B * ker(eq * B, p)
        if B.ncols():
            Hs.append(change(B, p))
    return Hs


def leaves(F, G, p, V=None, d=0):
    V = P.matid(4) if V is None else V
    Hs = constraint(F, G, p)
    if not Hs or d > 10:
        yield V
        return
    for T in Hs:
        a, b = step(F, G, T)
        W = V * T
        # only a primitive point
        if int(W.content()) % p:
            yield from leaves(a, b, p, W, d + 1)


def intersect(A, B):
    Z = block(A * abs(B.matdet()), B * abs(A.matdet())).mathnf()
    assert abs(Z.matdet()) == abs(A.matdet() * B.matdet())
    U = Z * Z.qflll()
    assert (A**-1 * U).denominator() == (B**-1 * U).denominator() == 1
    return U


def lattices4(F, G, pr):
    lanes = [list(leaves(F, G, p)) for p in pr]

    def descend(A, i):
        if i == len(lanes):
            yield A
        else:
            for B in lanes[i]:
                yield from descend(intersect(A, B), i + 1)

    yield from descend(P.matid(4), 0)


def box(V, H):
    w = V**-1
    return [int((H * sum(abs(w[i, j]) for j in range(4))).floor()) for i in range(4)]


def roots(a, b, c):
    if not a:
        if b:
            return [] if c % b else [-c // b]
        return None if not c else []
    d = b * b - 4 * a * c
    if d < 0:
        return []
    r = isqrt(d)
    if r * r != d:
        return []
    return [s // (2 * a) for s in (-b + r, -b - r) if not s % (2 * a)]


def triples(c, x, y, z):
    return (
        c[9],
        c[3] * x + c[6] * y + c[8] * z,
        c[0] * x * x
        + c[1] * x * y
        + c[2] * x * z
        + c[4] * y * y
        + c[5] * y * z
        + c[7] * z * z,
    )


def search_box(V, F, G, m):
    order = sorted(range(4), key=lambda i: m[i])
    U = P.matconcat([V[i] for i in order])
    limits = [m[i] for i in order]
    f, g = [flat(U.mattranspose() * Z * U).python() for Z in (F, G)]
    for x, y, z in product(*(range(-v, v + 1) for v in limits[:3])):
        a, b, c = triples(f, x, y, z)
        a1, b1, c1 = triples(g, x, y, z)
        rr = roots(a, b, c)
        if rr is None:
            rr = roots(a1, b1, c1)
        if rr is None:
            rr = [0, 1]
        for t in rr:
            if (
                abs(t) <= limits[-1]
                and (x or y or z or t)
                and (a1 * t + b1) * t + c1 == 0
            ):
                v = U * P([x, y, z, t]).Col()
                assert (
                    (v.mattranspose() * F * v)[0] == (v.mattranspose() * G * v)[0] == 0
                )
                yield v.python()


def run(entry, solver=search_box):
    H, n, k, Z = entry
    F, G = curved(Z["F"]), curved(Z["G"])
    hits = []
    extra = {}
    counts = [0, 0, 0]

    def visit(V, i):
        bounds = box(V, H)
        m = [max(a, 2) for a in bounds]
        count = prod(2 * a + 1 for a in sorted(m)[:3])
        if count > 12000 and i < 4:
            p = [13, 11, 7, 5][i]
            depth = min(
                3, int(count > 200000) + int(count > 5000000) + int(count > 100000000)
            )
            if (p, depth) not in extra:
                extra[p, depth] = list(leaves(F, G, p, d=10 - depth))
            for W in extra[p, depth]:
                visit(intersect(V, W), i + 1)
            return
        counts[1] += 1
        counts[2] += count
        hits.extend(solver(V, F, G, m))

    for V in lattices4(F, G, [23, 31, 163, 2801, 5059]):
        counts[0] += 1
        visit(V, 0)
    return n, k, Z["h"], *counts, hits


def entries(H, focus=True):
    return [
        (
            max(H, 10**18)
            if focus and row["k"] == -13178340870 and z["h"] == 138
            else H,
            n,
            row["k"],
            z,
        )
        for n, C in enumerate(json.load(open("covers4.json")), 1)
        for row in C["candidates"]
        for z in row["lifts"]
    ]


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions are required")
    from multiprocessing import Pool

    H = int(sys.argv[1]) if len(sys.argv) > 1 else 10**16
    print("common height", H, "selected 4-cover", max(H, 10**18))
    with Pool(int(sys.argv[2]) if len(sys.argv) > 2 else 2) as pool:
        for answer in pool.imap(run, entries(H)):
            print(*answer, flush=True)
