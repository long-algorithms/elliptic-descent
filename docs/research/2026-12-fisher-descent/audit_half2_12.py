"""Independent polynomial check of the norm and split-prime tests on C6."""

from fractions import Fraction as Q
from itertools import combinations_with_replacement
from math import prod
from sympy import sqrt_mod
from flint import nmod_mat
from check_reduce2 import M, entries, matrix, read, unpack, inputs, verify
from half2_12 import point, normalize, forms, evaluate
from check_transfer12 import products
from trace12 import o, T, theta


def audit():
    # Convolution with exponents, reducing the three relations in reverse order.
    q, delt = [tuple(map(Q, theta[k])) for k in ("q", "delta")]
    d = 828680528299

    def expand(a):
        assert len(a) == 8
        return {(i % 2, (i >> 1) % 2, i >> 2): Q(t) for i, t in enumerate(a)}

    def mul(a, b):
        out = {}

        def term(i, j, k, x):
            if k >= 2:
                term(i, j, k - 2, x * delt[0])
                term(i + 1, j, k - 2, x * delt[1])
            elif j >= 2:
                term(i, j - 2, k, x * q[0])
                term(i + 1, j - 2, k, x * q[1])
            elif i >= 2:
                term(i - 2, j, k, x * d)
            else:
                out[i, j, k] = out.get((i, j, k), 0) + x

        for (i, j, k), x in a.items():
            for (l, m, n), y in b.items():
                term(i + l, j + m, k + n, x * y)
        return out

    doc = read("norm_point12")
    x, y, t = map(expand, doc)
    assert any(t.values())
    G = read("norm_small12")["gram"]
    assert G[0][1] == G[1][0]
    a, b, c = [expand(z) for z in [*G[0], G[1][1]]]
    A, B, C, H = mul(a, mul(x, x)), mul(b, mul(x, y)), mul(c, mul(y, y)), mul(t, t)
    assert all(A[j] + 2 * B[j] + C[j] == H[j] for j in t)
    assert max(int(z).bit_length() for row in doc for z in row) == 8215
    point(doc)
    for j in range(24):
        u, v = divmod(j, 8)
        test = [row[:] for row in doc]
        test[u][v] = str(int(test[u][v]) + 1)
        try:
            point(test)
        except AssertionError:
            continue
        raise AssertionError(j)
    print("Polynomial norm verified and 24 mutations rejected", flush=True)


def dot(a, b):
    return sum(x * y for x, y in zip(a, b, strict=True))


def mon(X, i):
    return list(map(prod, combinations_with_replacement(X, i)))


def lift(p, red):
    F, G = o["F"], o["G"]
    U, V = [list(map(red, row)) for row in T[:2]]
    for i in range(p):
        for j in range(p):
            X = [1, i, j, 0]
            m = mon(X, 2)
            a, b = [
                sum(X[l] * z for l, z in enumerate([row[3], row[6], row[8]]))
                for row in (F, G)
            ]
            den = (a * G[9] - b * F[9]) % p
            if den == 0:
                continue
            X[-1] = (dot(G, m) * F[9] - dot(F, m) * G[9]) * pow(den, -1, p) % p
            m = mon(X, 2)
            if dot(F, m) % p or dot(G, m) % p:
                continue
            w2 = dot(o["f"], m) * pow(o["m"], -1, p) % p
            if not w2:
                continue
            for w in sqrt_mod(w2, p, all_roots=True):
                v2 = (dot(U, mon(X, 4)) + w * dot(V, mon(X, 3))) % p
                if not v2:
                    continue
                for v in sqrt_mod(v2, p, all_roots=True):
                    yield X, w, v


def split(p, r, u, e, cert):
    def red(x):
        return int(x.numerator) * pow(int(x.denominator), -1, p) % p

    def K(x):
        return (red(Q(x[0])) + r * red(Q(x[1]))) % p

    def at(x):
        return (
            dot(map(red, entries(M(x))), [1, r, u, r * u, e, r * e, u * e, r * u * e])
            % p
        )

    assert (
        (r * r - 828680528299) % p
        == (u * u - K(theta["q"])) % p
        == (e * e - K(theta["delta"])) % p
        == 0
    )
    U, R, coeff, g, t, b = cert

    def mat(rows):
        return nmod_mat([list(map(at, row)) for row in rows], p)

    # Recompute the covector by solving a two-row system in the residue field.
    z = read("norm_small12")
    x, y, h = [at(unpack(a)) for a in read("norm_point12")]
    assert h == at(t) != 0
    W = mat([[M(x.bar()) for x in row] for row in U[:2]]) * at(unpack(z["scalar"]))
    C = mat([list(map(unpack, row)) for row in z["covectors"]])
    R = mat(R)
    H = W * R * W.transpose()
    B = nmod_mat([[x, y]], p) * C * H.inv() * W * R
    assert B == mat([b])
    D = B.transpose() * B - R * (h * h % p)
    assert D.rank() == 1 and D[0, 0]
    S = products()[:4]
    P = mat(S)
    P1 = mat([[x.bar() for x in row] for row in S])
    coeff = mat(coeff)
    g = mat([g])
    count = 0
    for X, w, v in lift(p, red):

        def f(row, i):
            return dot(map(K, row), mon(X, i)) % p

        Y = [(f(a, 3) + w * f(b, 2)) * pow(v, -1, p) % p for a, b in theta["forms"]]
        f1, f2, f3, f4 = [f(row, i) for i, row in enumerate(theta["sections"], 1)]
        F = (w * f1 + f2 + (w * f3 + f4) * pow(v, -1, p)) % p
        Pt = nmod_mat([Y + X], p).transpose()
        A, A1 = P * Pt, P1 * Pt
        m, mp = A[0, 0], A1[0, 0]
        n = 2 * F * pow(w * K(theta["multiplier"]), -1, p) - (m + mp) / 2
        assert n * n == m * mp
        if not n * (m + n):
            continue
        a = A * (1 / m)
        ap = A1 * (1 / n)
        assert (a.transpose() * R * a)[0, 0] * h * h == (g * ap)[0, 0] ** 2
        plus, minus = (B * a + g * ap)[0, 0], (B * a - g * ap)[0, 0]
        assert plus * minus * D[0, 0] == (D * a)[0, 0] ** 2
        vals = coeff * Pt
        assert vals[0, 0] == m
        assert evaluate(m, vals[1, 0], vals[2, 0], n) == plus / (1 + ap[0, 0])
        count += 1
        if count == 8:
            break
    assert count == 8
    print(p, count, "affine evaluations verified", flush=True)


def run():
    audit()
    b, g, t = normalize()
    U, _ = verify(*inputs())
    R = matrix(list(map(unpack, read("rank_two12"))))
    cert = U, R, forms(b, g), g, t, b
    for place in [(151, 142, 7, 99), (179, 14, 129, 2), (211, 28, 6, 28)]:
        split(*place, cert)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    run()
