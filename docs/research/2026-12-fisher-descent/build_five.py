"""Construct fifth-stage equations and pushouts from fourth-stage models.

Polar vectors are search witnesses. A different solver might return
equivalent tangent choices. Check the exported equations and points
independently with check_local.py.
"""

import json
from pathlib import Path
import sys
from math import isqrt
from descent import P, block, curved, flat, integral, mat, parts, sf, small, witness
from companion import companion, twist
from make8 import splitting, field
from pushout import cons

POLAR = {
    3: [0, 1, 1, 1],
    12: [5833686, -3320, 4392440, -4753810],
    13: [559384, -1455028, -770945, -1117300],
    15: [729, 211, -122, -38],
    16: [24, 27, -16, -17],
    22: [1641, 85, -666, 2764],
}
CHANGES = {12: -399, 13: 814, 16: -1656013299}


def space(M):
    """Find a maximal isotropic space of a hyperbolic rational form."""
    U = P.matid(M.ncols())
    basis = []
    while U.ncols():
        N = U.mattranspose() * M * U
        v = integral(witness(N))
        y = N * v
        if len(v) == 2:
            basis.append(U * v)
            break
        J = y.mattranspose().Mat().matkerint()
        w = J.matinverseimage(v)
        # complete the primitive isotropic vector in the saturated kernel
        a, b, c = w.Mat().matsnf(1)
        assert abs(c[len(w) - 1, 0]) == 1

        V = J * P.matconcat(list(a**-1)[:-1])
        assert abs((V.mattranspose() * N * V).matdet()) * y.content() ** 2 == abs(
            N.matdet()
        )
        basis.append(U * v)
        U = U * V
    return P.matconcat(basis)


def red(X):
    X = integral(X)
    _, v, h = X.matsnf(1)

    def sq(n):
        # Extra trial primes from the earlier two odd-sign twists.
        # A partial square extraction changes efficiency only.
        n = abs(n)
        D = 1
        for q in [
            2,
            3,
            5,
            7,
            11,
            19,
            41,
            61,
            179,
            337,
            649849,
            7302509,
            47,
            71,
            103,
            131,
            139,
            223,
            239,
            271,
            1669,
            99312839,
        ]:
            t = int(n.valuation(q))
            D *= q ** (t // 2)
            n /= q**t
        if n.issquare():
            return D * isqrt(int(n))
        for q, m in P.factor(n, 100000).python():
            D *= q ** (m // 2)
            if m % 2 and isqrt(q) ** 2 == q:
                D *= isqrt(q)
        return D

    K = v * P.matdiagonal([P(1) / sq(h[j, j]) for j in range(h.ncols())])
    H = integral(K).mathnf() * K.content()
    C = H * integral(H).qflll()
    R = C.mattranspose() * X * C
    assert R.denominator() == 1
    return C, integral(R)


def solve(M, D, t):
    m = M * M.matdet()
    R, I = parts(m)
    S = integral(
        block(block(I, R).mattranspose(), block(R, D * I).mattranspose()).mattranspose()
    )
    C, T = red(S)
    W = C * space(T)
    U = mat([[W[i, j] + t * W[i + 3, j] for j in range(3)] for i in range(3)])
    N = U.mattranspose() * m * U
    N0, N1 = parts(N)
    assert N1 == N1 * 0
    if not N0.matdet():
        for v in N0.matker():
            if any(U * v):
                return U * v
        raise ValueError
    C, Q = red(N0)
    U = U * C
    e = sf(int(-D * Q.matdet()))
    J = mat(
        [
            [Q[i, j] if i < 3 and j < 3 else -e * int(i == j) for j in range(4)]
            for i in range(4)
        ]
    )
    C, T = red(J)
    v = C * witness(T)
    z = P(list(v)[:3]).Col()
    if not v[3]:
        return U * z
    H = integral((Q * z).mattranspose().Mat()).matkerint()
    A = H.mattranspose() * Q * H
    if A[0, 0] == 0:
        return U * H[0]
    a = -A.matdet() / D
    b = P(isqrt(int(a.numerator()))) / isqrt(int(a.denominator()))
    assert b * b == a
    w = U * H * P([-A[0, 1] + b * t, A[0, 0]]).Col()
    assert w.mattranspose() * M * w == 0
    return w


def getdata(s):
    E, C, row, lift, info = json.loads(Path(s).read_text())
    F, G, M, l0, k0 = companion(C, row, lift, info)
    a, r, D = twist(F, G, info["dual"][0])
    print("fields", D, info["dual"][0], flush=True)
    t = P(f"Mod(t,t^2-({D}))")
    Q = F * (a + t * r) + G
    f, g = [curved(lift[z]) for z in ["F", "G"]]
    return E, C, row, lift, info, Q, f, g, M, k0, l0, D, t


def polar(Q, D, t, w):
    R = Q / block(*parts(Q)).content()
    i = next(j for j, v in enumerate(w) if v)
    u = P(w).Col()
    l = R * u
    a = (u.mattranspose() * l)[0]
    assert a
    V = P.matconcat([a * x - u * l[m] for m, x in enumerate(P.matid(4)) if m != i])
    H = V.mattranspose() * R * V / a
    v = solve(H, D, t)
    z = small(R * V * v, D, t)
    assert (z.mattranspose() * R**-1 * z)[0] == 0
    return z


def split(p, A, B, M, D, t, k0, m):
    Z, h = splitting(A, B, curved(M * flat(p * p.mattranspose())), D)
    a = Z[0, 0]
    u = Z[0] / a
    H = u * u.mattranspose() - Z / a
    d = h.poldisc()
    r = H[1, 1] / d

    def sqrt(z):
        n = P(isqrt(int(z.norm().numerator()))) / isqrt(int(z.norm().denominator()))
        assert n * n == z.norm()
        for y in [n, -n]:
            x = (z.lift().polcoef(0) + y) / 2
            if x > 0 and x.issquare():
                q = P(isqrt(int(x.numerator()))) / isqrt(int(x.denominator()))
                ans = q + t * z.lift().polcoef(1) / (2 * q)
                assert ans**2 == z
                return ans
        raise ValueError("nonsquare")

    v = H[1] / sqrt(r) / d
    assert a * (u * u.mattranspose() - d * v * v.mattranspose()) == Z
    e = k0 * m * a

    # primitive generator
    def vec(u, v):
        return P(
            [x.lift().polcoef(i) for q in [u, v] for x in q for i in range(2)]
        ).Col()

    Y = P.matconcat(
        [vec(u, v), vec(t * u, t * v), vec(d * v, u), vec(t * d * v, t * u)]
    )
    N = integral(Y).mattranspose().mathnf() * Y.content()
    U = N.mattranspose() ** -1
    T = Y * U
    H = U * T.qflll()
    r = H[0, 0] + t * H[1, 0]
    s = H[2, 0] + t * H[3, 0]
    u, v = r * u + d * s * v, r * v + s * u
    e = e / (r * r - d * s * s)

    def coreL(e):
        a, b = e.lift().polcoef(0), e.lift().polcoef(1)
        c = P([a, b]).content()
        q = P(1)
        for z, k in P.factor(c).python():
            if z < 10**7 or P(z).isprime():
                q *= P(z) ** (k // 2)
            elif k % 2 == 0:
                q *= P(z) ** (k // 2)
            elif isqrt(z) ** 2 == z:
                q *= P(isqrt(z)) ** k
            else:
                print("unremoved", z, flush=True)
                continue
        E = mat([[a, D * b], [b, a]]) / c
        n = 1
        for z, k in P.factor(abs(E.matdet())).python():
            if z < 10**7 or P(z).isprime():
                n *= z ** (k // 2)
            elif k % 2 == 0:
                n *= z ** (k // 2)
            elif isqrt(z) ** 2 == z:
                n *= isqrt(z) ** k
            else:
                print("remaining", z, flush=True)
                continue
        J = block(E, n * P.matid(2)).mathnf()
        assert abs(J.matdet()) == n
        S = J * (P.matdiagonal([1, isqrt(abs(D))]) * J).qflll()
        return q * (S[0, 0] + t * S[1, 0])

    z = coreL(e)
    u, v, e = u * z, v * z, e / (z * z)
    z = coreL(d)
    ds = z
    v, d = v * z, d / (z * z)
    return p, d, e, u, v, ds


def construct(i, source=None, vector=None):
    P.setrand(1)
    s = source if source is not None else f"lfour{i}_1.json"
    E, C, row, lift, info, Q, A, B, M, k0, l0, D, t = getdata(s)
    m = info["classes"][0]
    p = polar(Q, D, t, POLAR[i] if vector is None else vector)
    print("plane", len(str(p)), flush=True)
    p, d, e, u, v, ds = split(p, A, B, M, D, t, k0, m)
    print("split", len(str(e)), flush=True)
    X = solve(P.matdiagonal([1, -d, -e]), D, t)
    a, b = X[0] / X[2], X[1] / X[2]
    assert a * a - d * b * b == e
    L = a * u + d * b * v
    Z = (b * u + a * v) / ds
    d *= ds**2
    cross = M * flat((p * l0.mattranspose() + l0 * p.mattranspose()) / 2)
    _, dump = field(t)
    o = dict(
        D=D,
        F=lift["F"],
        G=lift["G"],
        f=info["form"],
        m=m,
        cross=list(map(dump, cross)),
        L=list(map(dump, L)),
        Z=list(map(dump, Z)),
        d=dump(d),
    )

    cons(o)
    return o


def rescale(o, r):
    """Recompute the norm solution after twisting the fifth equation by r."""
    P.setrand(1)
    o = o.copy()
    D = o["D"]
    t = P(f"Mod(t,t^2-({D}))")
    load, dump = field(t)
    m = o["m"]
    n = sf(m * r)
    d = load(o["d"])
    V = solve(P.matdiagonal([1, -d, -P(n) / m]), D, t)
    a, b = V[0] / V[2], V[1] / V[2]
    assert (a * a - d * b * b) * m == n
    L, Z = [[load(x) for x in o[k]] for k in ["L", "Z"]]
    o["L"] = [dump(a * x + d * b * y) for x, y in zip(L, Z)]
    o["Z"] = [dump(b * x + a * y) for x, y in zip(L, Z)]
    o["m"] = n

    cons(o)

    return o


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    for arg in sys.argv[1:]:
        i = int(arg)
        o = construct(i)
        if i in CHANGES:
            o = rescale(o, CHANGES[i])
        assert o["m"] in json.loads(Path(f"lfour{i}_1.json").read_text())[-1]["classes"]
        path = Path(f"rebuilt-dlfour{i}_1.json")
        path.write_text(json.dumps(o))
        print(
            i,
            path,
            "same coefficients",
            o == json.loads(Path(f"dlfour{i}_1.json").read_text()),
            flush=True,
        )
