"""Companion pushout forms on the four-coverings."""

import json
from math import isqrt

from descent import (
    P,
    block,
    curved,
    flat,
    ij,
    integral,
    mat,
    parts,
    small,
    solveL,
    witness,
)
from quadratic_descent import sf


def other(pair, R, k):
    # Interchange the two blocks of C3 to get the complementary pair of cones.
    x = P("x")
    a, b, c = [R[0, i] + x * R[1, i] for i in range(3)]
    q = b * b - 4 * a * c
    D = sf(int(q.poldisc()))
    t = P(f"Mod(t,t^2-({D}))")
    eps = (-q.polcoef(1) + t * isqrt(int(q.poldisc()) // D)) / (2 * q.polcoef(2))
    a, b, c = [R[0, i] + eps * R[1, i] for i in range(3)]
    d = b / (2 * a)
    u, v, w = [(pair[0][i] + eps * pair[1][i]) / (a * k) for i in range(3)]
    M = mat([[2, 0, 0], [0, -2 * u, -v], [0, -v, -2 * w]])
    z = small(solveL(M, D, t), D, t)
    l = (M * z).Vec()
    m = P([l[1], l[2], l[0], l[0] * d])
    X, Y = parts(m.Mat())
    scale = block(X, Y).content()
    return D, X / scale, Y / scale


def pencil(C, k):
    return [
        curved([p[0], p[1], 0, 0, p[2], 0, 0, -k * q[0], -k * q[1], -k * q[2]])
        for p, q in zip(C["p"], C["conic"])
    ]


def tangentlines(N):
    # Factor rank-two pushout into conjugate tangents and recover the two generator lines.
    B = 2 * N
    a = B[0, 0]
    j = next(j for j in range(1, 4) if B[0, j] ** 2 != a * B[j, j])
    c = B[0, j] ** 2 - a * B[j, j]
    D = sf(int(c))
    t = P(f"Mod(t,t^2-({D}))")
    l = B[j] * a - B[0, j] * B[0] + t * isqrt(int(c) // D) * B[0]
    return D, t, l


def conditions(F, G, N):
    # In the tangent plane the correct pencil member restricts to a repeated line.
    D, t, l = tangentlines(N)
    U = l.mattranspose().matker()
    A = U.mattranspose() * F * U
    B = U.mattranspose() * G * U
    r = None
    for i in range(2):
        for j in range(i + 1, 3):
            x = P("x")

            def minor(M):
                return M[i, i] * M[j, j] - M[i, j] ** 2

            q = minor(A + x * B)
            if q.poldegree() == 2 and q.poldisc() == 0:
                r = -q.polcoef(1) / (2 * q.polcoef(2))
                break
        if r is not None:
            break
    if r is None:
        x = P("x")
        g = 0
        for i in range(2):
            for j in range(i + 1, 3):

                def minor(M):
                    return M[i, i] * M[j, j] - M[i, j] ** 2

                g = P.gcd(g, minor(A + x * B))
        assert g.poldegree() >= 1
        r = -g.polcoef(g.poldegree() - 1) / (g.poldegree() * g.pollead())
    L = U * (A + r * B).matker()
    assert L.ncols() == 2

    def bil(H):
        B = L.mattranspose() * H * L
        return P([B[0, 0], 2 * B[0, 1], B[1, 1]]).Col()

    M = P.matconcat([bil(curved(e)) for e in P.matid(10)])
    X, Y = parts(bil(G).mattranspose().matker().mattranspose() * M)
    return block(X.mattranspose(), Y.mattranspose()).mattranspose()


from itertools import combinations_with_replacement

ix = list(combinations_with_replacement(range(4), 4))
ii = [[ix.index(tuple(sorted(a + b))) for b in ij] for a in ij]


def mul(c, d):
    v = [0] * 35
    for x, row in zip(c, ii):
        for y, i in zip(d, row):
            v[i] += x * y
    return P(v).Col()


def quotient(F, G):
    J = P.matconcat([mul(flat(m), e) for m in (F, G) for e in P.matid(10)])
    return J.mattranspose().matker().mattranspose()


def sub(N, maps):
    return sum(flat(N)[i] * mul(maps[j], maps[k]) for i, (j, k) in enumerate(ij))


def ratio(u, v):
    j = next(i for i in range(len(v)) if v[i])
    c = u[j] / v[j]
    assert c and u == c * v
    return c


def push(C, row, lift, dual):
    k = row["k"]
    F, G = pencil(C, k)
    N = curved(row["push"])
    D, X, Y = dual
    N2 = X.mattranspose() * X - D * Y.mattranspose() * Y
    W = (
        block(conditions(F, G, N).mattranspose(), conditions(F, G, N2).mattranspose())
        .mattranspose()
        .matker()
    )
    assert W.ncols() == 3
    w = next(b for b in W if block(block(flat(F), flat(G)), b).matrank() == 3)
    H = curved(integral(w))
    J = quotient(F, G)
    c = ratio(J * mul(flat(N), flat(N2)), J * mul(flat(H), flat(H)))
    F, G = [curved(lift[r]) for r in ["F", "G"]]
    J = quotient(F, G)
    maps = [P(a).Col() for a in lift["map"]]
    M = P.matconcat([mul(maps[4], e) for e in P.matid(10)])
    root = (J * M).matinverseimage(J * sub(H, maps))
    root = integral(root)
    c = ratio(J * sub(N2, maps), J * mul(root, root))
    b = sf(int(c.numerator())) * sf(int(c.denominator()))
    z = witness(P.matdiagonal([1, -D, -b]))
    a1, a2 = z[0], z[1]
    e = (a1 * a1 - D * a2 * a2) / c
    r = P(isqrt(int(e.numerator()))) / isqrt(int(e.denominator()))
    assert r * r == e
    # trace(mu*l) + 2*N(sqrt(mu*l)), with a harmless factor of two removed
    u = sum((a1 * X[0, i] + D * a2 * Y[0, i]) * maps[i] for i in range(4))
    f = u + r * c * root
    Z = block(flat(F), flat(G))
    Q = Z.mattranspose().matkerint()
    v = Q.mattranspose() * f
    scale = v.content()
    res = Q.mattranspose().matsolvemod(0, v / scale)
    res -= Z * ((Z.mattranspose() * Z) ** -1 * Z.mattranspose() * res).round()
    assert Q.mattranspose() * res == v / scale
    return {
        "form": res.python(),
        "root": root.python(),
        "c": [int(c.numerator()), int(c.denominator())],
        "mu": [int(a1), int(a2)],
        "factor": [int(scale.numerator()), int(scale.denominator())],
    }


from itertools import combinations

from descent import assign, image, label, model, slist, val
from witnesses import evalq, section


def finite_label(p, w, f, g, h):
    # Newton lift in two variables, retaining the other two coordinates.
    x = list(w)
    for it in range(12):

        def grad(q):
            a = [0] * 4
            for (i, j), v in zip(ij, q):
                a[i] += v * x[j]
                a[j] += v * x[i]
            return a

        u, v = grad(f), grad(g)
        i, j = min(
            combinations(range(4), 2),
            key=lambda z: val(u[z[0]] * v[z[1]] - v[z[0]] * u[z[1]], p),
        )
        det = u[i] * v[j] - v[i] * u[j]
        e = val(det, p)
        a = evalq(f, x)
        b = evalq(g, x)
        r = min(val(a, p), val(b, p))
        assert r > 2 * e
        c = evalq(h, x)
        if c and val(c, p) + (2 if p == 2 else 0) < r - e:
            return label(c, p), x
        m = p ** (2 * (r - e))
        inv = pow(det // p**e, -1, m)
        x[i] = (x[i] + ((b * u[j] - a * v[j]) // p**e) * inv) % m
        x[j] = (x[j] + ((a * v[i] - b * u[i]) // p**e) * inv) % m
    raise ArithmeticError("failed Newton lift")


def real_label(w, f, g, h):
    i, a, b = w
    r, s, poly = section(f, g, i)
    X = P("x")
    Y = evalq(h, [r, i * r, X * r, s])
    L = P(a) / 10**8
    R = P(b) / 10**8
    for _ in range(200):
        if P.subst(Y, "x", L) and P.subst(Y, "x", R) and Y.polsturm([L, R]) == 0:
            return int(P.subst(Y, "x", L) < 0)
        t = (L + R) / 2
        if P.subst(poly, "x", t) * P.subst(poly, "x", L) < 0:
            R = t
        else:
            L = t
    raise ArithmeticError("failed real lift")


def generate():
    P.setrand(12)
    E = json.load(open("fisher.json"))
    A, B = model(E["curve"])
    S = slist(A, B)
    local = json.load(open("local.json"))
    groups = {p: image(A, B, p) for p in S}
    result = []
    obj = json.load(open("covers4.json"))
    for C in obj:
        for row in C["candidates"]:
            if not row["lifts"]:
                continue
            dual = other(C["p"], mat(C["conic"]), row["k"])
            for lift in row["lifts"]:
                info = push(C, row, lift, dual)
                D, X, Y = dual
                info["dual"] = [D, X.python()[0], Y.python()[0]]
                wit = local[len(result)]
                f, g = lift["F"], lift["G"]
                h = info["form"]
                offset = {0: real_label(wit["0"], f, g, h)}
                for p in S[1:]:
                    offset[p], x = finite_label(p, wit[str(p)], f, g, h)
                sol = assign(S, groups, offset)
                info.update({"offsets": list(offset.values()), "classes": sol})
                result.append(info)
                print(row["k"], lift["h"], len(sol), sol[:2], flush=True)
    return result


if __name__ == "__main__":
    import sys

    if not __debug__:
        raise RuntimeError("Assertions are required")
    obj = generate()
    with open(sys.argv[1] if len(sys.argv) > 1 else "rebuilt5.json", "w") as out:
        json.dump(obj, out, separators=(",", ":"))
