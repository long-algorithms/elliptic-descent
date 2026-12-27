"""Reconstruct the companion via a polar conic, then split and scale its paired tangents."""

from make8 import field, splitting
from companion import companion, inputs, twist
from descent import P, mat, curved, flat, block, witness, integral, parts, small
from quadratic_descent import sf
from fifth import mul, quotient
from math import isqrt
import json


def setup():
    P.setrand(1)
    C, row, lift, info = list(inputs())[16]
    F, G, M, l0, k0 = companion(C, row, lift, info)
    A, B = [curved(lift[k]) for k in ("F", "G")]
    a, r, D = twist(A, B, 224221206)
    assert D == 35
    t = P(f"Mod(t,t^2-{D})")
    Q = A * (a + t * r) + B
    return F, G, M, l0, k0, A, B, D, t, Q


F, G, M, l0, k0, A, B, D, t, Q = setup()


def plane():
    # A soluble polar section. The search over polars is not needed for replay.
    R = Q * 5727567529609 * 2
    w = P([1, 0, 0, -4]).Col()
    l = R * w
    q = (w.mattranspose() * l)[0]
    X = P.matconcat([q * e - w * l[j] for j, e in enumerate(P.matid(4)) if j != 0])
    T = X.mattranspose() * R * X / q
    assert T.matdet() == q**2 * R.matdet()
    x = X * solveL(T, D, t)
    assert x.mattranspose() * Q * x == 0 and x != x * 0
    return small(Q * x, D, t)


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


def split(p):
    assert (p.mattranspose() * Q**-1 * p)[0] == 0
    # use a rationally scaled primitive tangent and split the corresponding rank-two form
    f, g = map(flat, [A, B])
    d0 = block(f, g).mattranspose().matker().mattranspose()
    V = d0 * M
    W = V.matinverseimage(d0 * flat(p * p.mattranspose()))
    assert V * W == d0 * flat(p * p.mattranspose())
    Z, h = splitting(F, G, curved(W), D)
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
    m = 1558728490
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
    u, v = u / (r * r - d * s * s), v / (r * r - d * s * s)
    e = e * (r * r - d * s * s)

    def coreL(e):
        a, b = e.lift().polcoef(0), e.lift().polcoef(1)
        c = P([a, b]).content()
        q = P(1)
        for z, k in P.factor(c, 100000).python():
            if z < 10**7:
                q *= P(z) ** (k // 2)
            elif k % 2 == 0:
                q *= P(z) ** (k // 2)
            elif isqrt(z) ** 2 == z:
                q *= P(isqrt(z)) ** k
            else:
                raise ValueError("Unexpected square class")
        E = mat([[a, D * b], [b, a]]) / c
        n = 1
        for z, k in P.factor(abs(E.matdet()), 100000).python():
            if z < 10**7:
                n *= z ** (k // 2)
            elif k % 2 == 0:
                n *= z ** (k // 2)
            elif isqrt(z) ** 2 == z:
                n *= isqrt(z) ** k
            else:
                raise ValueError("Unexpected local denominator")
        J = block(E, n * P.matid(2)).mathnf()
        assert abs(J.matdet()) == n
        S = J * (P.matdiagonal([1, 6]) * J).qflll()
        return q * (S[0, 0] + t * S[1, 0])

    z = coreL(e)
    u, v, e = u * z, v * z, e / (z * z)
    z = coreL(d)
    ds = z
    v, d = v * z, d / (z * z)
    return p, d, e, u, v, ds


def create():
    p = plane()
    print("Found the companion tangent", flush=True)
    # Reset the random state for reproducible rational conic reduction.
    setup()
    p, d, e, u, v, ds = split(p)
    _, dump = field(t)
    X = solveL(P.matdiagonal([1, -d, -e]), D, t)
    a, b = X[0] / X[2], X[1] / X[2]
    assert a * a - d * b * b == e
    L = a * u + d * b * v
    Z = b * u + a * v
    Z = Z / ds
    d = d * ds**2
    m = 1558728490
    K = M / (k0 * m)

    def prod(x, y):
        return K * flat((x * y.mattranspose() + y * x.mattranspose()) / 2)

    o = json.load(open("cover8.json"))
    W = P(o["f"]).Col() / m
    J = block(flat(A), flat(B)).mattranspose().matker().mattranspose()
    assert J * prod(l0, l0) == J * W
    H = prod(L, l0)
    V = prod(Z, l0)
    P2 = flat(p * p.mattranspose())
    assert J * (prod(L, L) - d * prod(Z, Z) - P2) == J * P2 * 0
    J = quotient(A, B)
    assert J * (mul(H, H) - d * mul(V, V) - mul(P2, W)) == J * mul(H, H) * 0
    # companion witness with explicit basis transfer
    z = dict(
        D=35,
        d=dump(d),
        H=[dump(a) for a in H],
        V=[dump(a) for a in V],
        plane=[dump(a) for a in p],
        L=[dump(a) for a in L],
        Z=[dump(a) for a in Z],
        F=flat(F).python(),
        G=flat(G).python(),
        l0=list(map(str, l0)),
        transfer=[[str(x) for x in r] for r in K.mattranspose()],
    )
    json.dump(z, open("rebuilt-comp7.json", "w"))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions are required")
    create()
