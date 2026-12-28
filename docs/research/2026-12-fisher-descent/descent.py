"""Cyclic lifts of binary quartics on curves with a single rational two-torsion point.
The command line runs the two Fisher regression fixtures. See README.md.
"""

import json
from math import isqrt
from pathlib import Path

from quadratic_descent import pari as P

from quadratic_descent import (
    Local,
    combine,
    factors,
    label,
    local_basis,
    model,
    relations,
    sf,
    val,
)

P.allocatemem(320000000, silent=True)


def mat(rows):
    return P.matrix(len(rows), len(rows[0]), [q for r in rows for q in r])


def ev(c, x, y):
    return sum(a * x ** (len(c) - i - 1) * y**i for i, a in enumerate(c))


def conv(a, b):
    return [
        sum(a[j] * b[k - j] for j in range(len(a)) if 0 <= k - j < len(b))
        for k in range(len(a) + len(b) - 1)
    ]


def integral(M):
    return M / M.content()


def unpack(Q, U, A, B, translated=False):
    # W-theta Q is square up to a constant, recover the two-dimensional pencil.
    W = U if translated else [4 * u - (A - 1) // 3 * q for q, u in zip(Q, U)]
    C = A * A - 4 * B
    theta = (P(f"Mod(t,t^2-{C})") - A) / 2
    h = [u - theta * q for q, u in zip(Q, W)]
    a = h[1] / (2 * h[0])
    b = (h[2] / h[0] - a * a) / 2
    assert list(conv([1, a, b], [1, a, b])) == [u / h[0] for u in h]
    u = [1, a.lift().polcoef(0), b.lift().polcoef(0)]
    v = [0, a.lift().polcoef(1), b.lift().polcoef(1)]
    l = integral(mat([u, v]).matker().mattranspose())
    pair = l.matkerint().mattranspose().python()
    f, g = pair
    m = mat([conv(f, f), conv(f, g), conv(g, g)]).mattranspose()
    r = m.matinverseimage(P(Q).Col())
    assert m * r == P(Q).Col()
    H = [int(x) for x in r]
    assert P(H).Col() == r
    return sf(W[0]), pair, H


def params(H):
    a, b, c = H
    M = mat([[2 * a, b, 0], [b, 2 * c, 0], [0, 0, -2]])
    pt = M.qfsolve()
    R = integral(M.qfparam(pt, 3))
    assert (R.mattranspose() * M * R)[0, 0] == 0
    return R


def slist(A, B):
    return [0] + sorted({2, *factors(B), *factors(A * A - 4 * B)})


def image(A, B, p):
    C = A * A - 4 * B
    D = sf(C)
    s = isqrt(C // D)
    L = Local(D, p)
    v = local_basis(A, B, C, D, s, L)
    sub = {0}
    for a in v:
        sub |= {b ^ (a & 7) for b in sub}
    return sub


def assign(S, sub, offset):
    """Solve the affine system of local squareclass cosets over F2."""
    cols = []
    for d in [-1] + S[1:]:
        cols.append(sum(label(d, p) << (3 * j) for j, p in enumerate(S)))
    for j, p in enumerate(S):
        for t in sub[p]:
            if t:
                cols.append(t << (3 * j))
    target = sum(offset[p] << (3 * j) for j, p in enumerate(S))
    n = len(cols)
    masks = {0}
    ok = False
    for z in relations(cols + [target]):
        if z >> n:
            masks = {m ^ (z % 2 ** len(S)) for m in masks}
            ok = True
        else:
            masks |= {m ^ (z % 2 ** len(S)) for m in masks}
    return sorted([combine([-1] + S[1:], m) for m in masks], key=abs) if ok else []


def sq(y, p, prec=140):
    if not p:
        return P(y).sqrt()
    return P(f"sqrt({y}+O({p}^{prec}))")


def local3(Q, pair, R, p, x, y, prec=140):
    q = ev(Q, x, y)
    assert q and label(q, p) == 0
    a, b = [ev(c, x, y) for c in pair]
    t = sq(q, p, prec)
    for s in [1, -1]:
        v = R**-1 * P([a, b, s * t]).Col()
        for u in [v[0], v[2]]:
            if p and u != 0:
                h = int(u.valuation(p))
                if u.padicprec(p) <= h + 3:
                    continue
                yield label(int((u / P(p) ** h).lift()) * p ** (h % 2), p), v
                break
            if not p and u != 0:
                yield int(u < 0), v
                break


def step3(E, j):
    """Parametrize the conic and retain the possible projective scale factors."""
    translated = E.get("translated", False)
    if translated:
        from check_four import model as translated_model
        A, B = translated_model(E["curve"])
        Q, U = E["forms"][j]
    else:
        A, B = model(E["curve"])
        Q, U, V = E["forms"][j]
    alpha, pair, H = unpack(Q, U, A, B, translated)
    R = params(H)
    S = slist(A, B)
    for k in (int(R.matdet()), int(P.Pol(pair[0]).polresultant(P.Pol(pair[1])))):
        S = sorted(set(S) | set(factors(k)))
    groups = {p: image(A, B, p) for p in S}
    cls = {}
    for p in S:
        if str(p) in E["witnesses"][j]:
            x, y = E["witnesses"][j][str(p)]
        else:
            x = 0
            y = 1
            while label(ev(Q, x, 1), p):
                x += 1
        ls = [l for l, v in local3(Q, pair, R, p, x, y)]
        assert ls and all((l ^ ls[0]) in groups[p] for l in ls)
        cls[p] = ls[0]
    sol = assign(S, groups, cls)
    assert set(S) == set(slist(A, B))
    return pair, R, sol


def parts(M):
    return [
        mat(
            [
                [M[i, j].lift().polcoef(k) for j in range(M.ncols())]
                for i in range(M.nrows())
            ]
        )
        for k in (0, 1)
    ]


def block(a, b):
    return P.matconcat([a, b])


def witness(M):
    z = integral(M).qfsolve()
    if z.type() == "t_MAT":
        z = z[0]
    assert z.type() == "t_COL" and z.mattranspose() * M * z == 0
    return z


def space(M):
    """Find a maximal isotropic space of a hyperbolic rational form."""
    U = P.matid(M.ncols())
    basis = []
    while U.ncols():
        N = U.mattranspose() * M * U
        v = witness(N)
        y = N * v
        j = next(i for i in range(len(v)) if v[i])
        r = P.matid(len(v))[j]
        V = block(y, r).mattranspose().matkerint()
        basis.append(U * v)
        if len(v) == 2:
            break
        U = U * V
    return P.matconcat(basis)


def solveL(M, D, t):
    """Trace-zero reduction followed by a quaternary representation problem."""
    m = M * M.matdet()
    R, I = parts(m)
    S = integral(
        block(block(I, R).mattranspose(), block(R, D * I).mattranspose()).mattranspose()
    )
    W = space(S)
    U = mat([[W[i, j] + t * W[i + 3, j] for j in range(3)] for i in range(3)])
    N = U.mattranspose() * m * U
    N0, N1 = parts(N)
    assert N1 == N1 * 0
    if not N0.matdet():
        z = N0.matker()
        for v in z:
            if U * v != U * v * 0:
                return U * v
        raise ValueError("degenerate")
    Q = integral(N0)
    e = sf(int(-D * Q.matdet()))
    J = mat(
        [
            [Q[i, j] if i < 3 and j < 3 else -e * int(i == j) for j in range(4)]
            for i in range(4)
        ]
    )
    v = witness(J)
    z = P(list(v)[:3]).Col()
    if not v[3]:
        return U * z
    H = (Q * z).mattranspose().Mat().matkerint()
    A = H.mattranspose() * Q * H
    if A[0, 0] == 0:
        return U * H[0]
    a = -A.matdet() / D
    b = P(isqrt(int(a.numerator()))) / isqrt(int(a.denominator()))
    assert b * b == a
    w = U * H * P([-A[0, 1] + b * t, A[0, 0]]).Col()
    assert w.mattranspose() * M * w == 0
    return w


def tensor(pair, R, k):
    """Take the tangent to a singular cone and form its primitive rational norm."""
    x = P("x")
    a, b, c = [pair[0][i] + x * pair[1][i] for i in range(3)]
    h = b * b - 4 * a * c
    D = sf(int(h.poldisc()))
    t = P(f"Mod(t,t^2-({D}))")
    eps = (-h.polcoef(1) + t * isqrt(int(h.poldisc()) // D)) / (2 * h.polcoef(2))
    a, b, c = [pair[0][i] + eps * pair[1][i] for i in range(3)]
    d = b / (2 * a)
    assert a * d * d == c
    u, v, w = [k * (R[0, i] + eps * R[1, i]) / a for i in range(3)]
    M = mat([[2, 0, 0], [0, -2 * u, -v], [0, -v, -2 * w]])
    z = solveL(M, D, t)
    assert z.mattranspose() * M * z == 0
    l = z.mattranspose() * M
    r = P([l[0], l[0] * d, l[1], l[2]])
    L, I = parts(r.Mat())
    N = L.mattranspose() * L - D * I.mattranspose() * I
    nr = integral(2 * N)
    if any(int(nr[i, i]) % 2 for i in range(4)):
        nr *= 2
    assert nr.matdet() == 0
    return D, t, d, M, z, nr


P.set_real_precision(220)


def padlabel(u, p):
    if not p:
        assert u != 0
        return int(u < 0)
    h = int(u.valuation(p))
    assert u != 0 and u.padicprec(p) > h + 3
    return label(int((u / P(p) ** h).lift()) * p ** (h % 2), p)


def samples(Q, p, seed):
    yield tuple(seed)
    if not p:
        yield 0, 1
        # Probe both sides of each real root for disconnected real loci.
        for u in P.Pol(Q).polrootsreal():
            for s in (-1, 1):
                yield int((u * 10**50).floor()) + s, 10**50
        return
    for x in range(-15, 16):
        yield x, 1
        if x:
            yield 1, x * p

    def rec(g, x, y, h):
        # x,y = current abscissa x+p^h u
        a = P("x")
        f = ev(g, x + p**h * a, 1)
        f /= p ** int(f.content().valuation(p))
        for r in f.polrootsmod(p):
            z = x + p**h * int(r.lift())
            w = h + 1
            for u in range(-10, 11):
                yield z + u * p**w, 1
            if h < 25:
                yield from rec(g, z, 1, w)

    yield from rec(Q, 0, 1, 0)
    for a, b in rec(Q[::-1], 0, 1, 0):
        if not a % p:
            yield b, a


def reps(E, j, pair, R, S, sol):
    """Realize every required local scale by a point on the binary quartic."""
    Q = E["forms"][j][0]
    data = {}
    for p in S:
        want = {label(k, p) for k in sol}
        d = {}
        for x, y in samples(Q, p, E["witnesses"][j].get(str(p), [0, 1])):
            g = ev(Q, x, y)
            if not g or label(g, p):
                continue
            for l, v in local3(Q, pair, R, p, x, y, 210):
                if l in want and l not in d:
                    d[l] = (x, y, v)
            if set(d) == want:
                break
        assert set(d) == want
        data[p] = d
    return data


def lift3(p, k, datum):
    x, y, v = datum
    if v[0] != 0:
        a = (v[0] / k).sqrt()
        b = v[1] / (k * a)
    else:
        b = (v[2] / k).sqrt()
        a = v[1] / (k * b)
    return [P([x, y, a, b]).Col(), P([x, y, -a, -b]).Col()]


def offset4(data, k, N, groups):
    off = {}
    for p, u in data.items():
        w = lift3(p, k, u[label(k, p)])
        vals = [(v.mattranspose() * N * v)[0] / 2 for v in w]
        h = [padlabel(t, p) for t in vals if t != 0]
        assert h and all((l ^ h[0]) in groups[p] for l in h)
        off[p] = h[0]
    return off


def small(z, D, t):
    # Clear denominator and remove common principal scaling by two-lattice reduction
    L, I = parts(z.Mat())
    m = block(
        block(L.mattranspose(), I.mattranspose()).mattranspose(),
        block(D * I.mattranspose(), L.mattranspose()).mattranspose(),
    )
    g = m.mattranspose().matkerint().mattranspose().matkerint()
    a = g[0]
    v = P([a[i] + t * a[i + len(z)] for i in range(len(z))]).Col()
    assert v[0] * z == z[0] * v
    return v


def normform(pair, R, k):
    D, t, d, M, z, N = tensor(pair, R, k)
    z = small(z, D, t)
    l = (M * z).Vec()
    l = P([l[0], l[0] * d, l[1], l[2]])
    sc = l[0].norm() / (N[0, 0] / 2)
    assert sc > 0 or D > 0
    return D, t, d, M, z, N, sc


def model4(h, Z):
    """Parametrize the quadratic-field cone, twist, then restrict scalars."""
    D, t, d, M, z, N, sc = Z
    a = h * sc
    b = sf(int(a.numerator())) * sf(int(a.denominator()))
    w = witness(P.matdiagonal([1, -D, -b]))
    mu = w[0] + t * w[1]
    # parametrisation of V^t M V = 0 by stereographic projection
    L = mat([[1, t, 0, 0], [0, 0, 1, t]])
    M2 = mat([[M[i, j] for j in (1, 2)] for i in (1, 2)])
    S = L.mattranspose() * M2 * L
    J = (M * z).Vec()
    T = P([J[1], J[2]]) * L
    V = [mu * z[0] * S]
    for i in range(2):
        U = L.mattranspose()[i].Vec()
        V.append(mu * (z[i + 1] * S - (U.Col() * T + T.Col() * U)))
    # z^t M V = -2mu*T^2, Norm = Norm(mu) times square
    F, G = [parts(x)[1] for x in V[1:]]
    r, s = parts(V[0])
    u, v = d.lift().polcoef(0), d.lift().polcoef(1)
    maps = [r - u / v * s, s / v] + [parts(x)[0] for x in V[1:]]
    # Witness for the square of the pushout function on the restricted model.
    q = mu.norm() / (sc * h)
    root = P(isqrt(int(q.numerator()))) / isqrt(int(q.denominator()))
    assert root**2 == q
    t0, t1 = parts(T.Mat())
    maps.append(2 * root * (t0.mattranspose() * t0 - D * t1.mattranspose() * t1))
    return integral(F), integral(G), maps


def det(F, G):
    return (F * P("x") + G).matdet()


ij = [(i, j) for i in range(4) for j in range(i, 4)]


def flat(F):
    return P([F[i, j] * (1 if i == j else 2) for i, j in ij]).Col()


def curved(f):
    return mat(
        [
            [
                f[ij.index((min(i, j), max(i, j)))] / P(1 if i == j else 2)
                for j in range(4)
            ]
            for i in range(4)
        ]
    )


def saturate(F, G):
    m = block(flat(F), flat(G))
    n = integral(m).mattranspose().matkerint().mattranspose().matkerint()
    return curved(n[0]), curved(n[1])


def ker(M, p):
    return (M * P.Mod(1, p)).matker().lift()


def rad(F, G, p):
    return ker(block(2 * F, 2 * G).mattranspose(), p)


def step(F, G, T):
    return saturate(*(T.mattranspose() * x * T for x in (F, G)))


def change(H, p):
    # columns H plus p Z^4
    W = block(H, p * P.matid(4)).mathnf()
    return W * W.qflll()


def primes(F, G):
    return factors(int(det(F * 2, G * 2).poldisc()))


def trim(F, G):
    # Simultaneous diagonalization at infinity
    if F.matdet() == 0:
        F, G = G, F
    A = -(F**-1) * G
    H = det(F, G)
    withprec = max(300, len(str(H)) * 2 + 50)
    P.set_real_precision(withprec)
    q = 0
    for r in P.polroots(H, precision=4 * withprec):
        Z = (P.matid(4) * r - A).matadjoint()
        C = F * Z
        j = max(range(4), key=lambda i: abs(C[i, i]))
        weight = abs(P.subst(H.deriv(), "x", r)).sqrt()
        q += ((C[j] * C[j].conj().mattranspose()).real()) / (abs(C[j, j]) * weight)
    v = int(max(q[i, i].exponent() for i in range(4)))
    B = (q * P(2) ** (int(2 * withprec) - v)).round()
    U = B.qflllgram()
    assert abs(U.matdet()) == 1
    P.set_real_precision(220)
    return U


def reduce_model(F, G):
    F, G = saturate(F, G)
    V = P.matid(4)
    for p, r in primes(F, G).items():
        while r >= 12:
            H = rad(F, G, p)
            if not H.ncols():
                break
            T = change(H, p)
            a, b = step(F, G, T)
            e = val(int(det(2 * a, 2 * b).poldisc()), p)
            if e >= r:
                break
            V = V * T
            F, G = a, b
            r = e
    T = trim(F, G)
    F, G = step(F, G, T)
    return F, G, V * T


def project(F, G, T, maps):
    # Keep the four quadrics on a common scale modulo the pencil.
    Z = block(flat(F), flat(G))
    X = P.matconcat([flat(T.mattranspose() * x * T) for x in maps])
    return (
        integral(X - Z * ((Z.mattranspose() * Z) ** (-1) * Z.mattranspose() * X))
        .mattranspose()
        .python()
    )


def generate(E):
    P.setrand(1)
    A, B = model(E["curve"])
    S = slist(A, B)
    groups = {p: image(-2 * A, A * A - 4 * B, p) for p in S}
    result = []
    for j in (0, 1):
        pair, R, sol = step3(E, j)
        data = reps(E, j, pair, R, S, sol)
        row = {"p": pair, "conic": R.python(), "candidates": []}
        result.append(row)
        for k in sol:
            Z = normform(pair, R, k)
            off = offset4(data, k, Z[5], groups)
            lifts = assign(S, groups, off)
            rec = {"k": k, "offsets": [off[p] for p in S], "lifts": []}
            row["candidates"].append(rec)
            if not lifts:
                continue
            rec["push"] = flat(Z[5] / 2).python()
            for h in lifts:
                f, g, maps = model4(h, Z)
                F, G, T = reduce_model(f, g)
                rec["lifts"].append(
                    {
                        "h": h,
                        "F": flat(F).python(),
                        "G": flat(G).python(),
                        "map": project(F, G, T, maps),
                    }
                )
            print(j + 1, k, lifts, flush=True)
    return result


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions are required")
    import sys

    E = json.loads(Path("fisher.json").read_text())
    obj = generate(E)
    path = Path(sys.argv[1] if len(sys.argv) > 1 else "rebuilt.json")
    path.write_text(json.dumps(obj, separators=(",", ":")) + "\n")
