"""Build the companion pencil and identify the two doubled embeddings."""

from descent import det, model4, reduce_model
from fifth import P, block, curved, flat, ij, isqrt, json, mat, mul, quotient, sf


def companion(C, row, lift, info):
    D, X, Y = info["dual"]
    t = P(f"Mod(t,t^2-({D}))")
    l = P(X) + t * P(Y)
    q = mat(C["conic"])
    k = row["k"]
    a, b, c = [q[0, i] + P("x") * q[1, i] for i in range(3)]
    H = b * b - 4 * a * c
    eps = (-H.polcoef(1) + t * isqrt(int(H.poldisc()) // D)) / (2 * H.polcoef(2))
    a, b, c = [q[0, i] + eps * q[1, i] for i in range(3)]
    d = b / (2 * a)
    u, v, w = [(C["p"][0][i] + eps * C["p"][1][i]) / (k * a) for i in range(3)]
    M = mat([[2, 0, 0], [0, -2 * u, -v], [0, -v, -2 * w]])
    assert l[3] == l[2] * d
    z = M**-1 * P([l[2], l[0], l[1]]).Col()
    assert (z.mattranspose() * M * z)[0] == 0
    # normalized model on the other pair of cones
    r = P(info["c"][0]) / info["c"][1]
    s = sf(int(r.numerator())) * sf(int(r.denominator()))
    f, g, maps = model4(s, (D, t, d, M, z, 0, P(1)))
    F, G, T = reduce_model(f, g)
    Y1 = [flat(T.mattranspose() * x * T) for x in maps]
    Y1 = Y1[2:4] + Y1[:2] + Y1[4:]
    Y0 = [P(x).Col() for x in lift["map"][:4]]
    root = P(info["root"]).Col()
    rr = P(isqrt(int((r / s).numerator()))) / isqrt(int((r / s).denominator()))
    Y0.append(rr * root)
    A, B = [curved(lift[r]) for r in ["F", "G"]]
    J0 = quotient(A, B)
    J1 = quotient(F, G)
    Z0 = block(flat(A), flat(B)).mattranspose().matker().mattranspose()
    V = block(*[flat(x) for x in (F, G)])
    # Transport odd sections by multiplying through by the fifth coordinate.
    W0 = P([int(i == 0) for i in range(10)]).Col()

    # every relation r_i*r_j = root*other solved on both sides. kernel for common operators
    def matspace(Y, J):
        l = P.matconcat([mul(Y[i], Y[j]) for i, j in ij])
        w = P.matconcat([mul(Y[4], e) for e in P.matid(10)])
        return J * l, J * w

    n1, m1 = matspace(Y1, J1)
    n0, m0 = matspace(Y0, J0)
    Z = block(n1, -m1).matker()
    mat1 = mat([[Z[i + 10, j] for j in range(Z.ncols())] for i in range(10)])
    mat0 = mat([[Z[i, j] for j in range(Z.ncols())] for i in range(10)])
    R0 = m0.matinverseimage(n0 * mat0)
    U = P.matconcat(Y1[:4] + [x for x in mat1] + list(V))
    W = P.matconcat(Y0[:4] + [x for x in R0] + [W0 * 0, W0 * 0])
    assert U.matrank() == 10
    C4to = U.matinverseimage(P.matid(10))
    PZ = W * C4to
    assert Z0 * PZ * U == Z0 * W
    mu, nu = info["mu"]
    root = P(info["root"]).Col()
    rat = P(info["c"][0]) / info["c"][1]
    scale = P(info["factor"][0]) / info["factor"][1]
    a = (mu**2 - D * nu**2) * rat
    r = P(isqrt(int(a.numerator()))) / isqrt(int(a.denominator()))
    L0 = curved(
        sum((mu * X[i] + D * nu * Y[i]) * Y1[i] for i in range(4))
        + (1 if rat > 0 else -1) * r / rr * Y1[4]
    )
    from itertools import combinations

    ms = [
        (i, j, k, l)
        for i, j in combinations(range(4), 2)
        for k, l in combinations(range(4), 2)
    ]

    def minors(R):
        return P([R[i, k] * R[j, l] - R[i, l] * R[j, k] for i, j, k, l in ms]).Col()

    M = P.matconcat([minors(X) for X in [L0, F, G, L0 + F, L0 + G, F + G]])
    z = M.matker()[0]
    a, b = z[3] / (z[0] + z[3] + z[4]), z[4] / (z[0] + z[3] + z[4])
    L0 = L0 + a * F + b * G
    assert L0.matrank() == 1
    l0 = L0[0]
    k0 = L0[0, 0] * scale
    assert (
        Z0 * (PZ * flat(l0 * l0.mattranspose()) - k0 * P(info["form"]).Col())
        == Z0 * W0 * 0
    )
    return F, G, PZ, l0, k0


def twist(F, G, d):
    # Translation of the binary quartic by the rational involution
    H = det(2 * F, 2 * G)
    f, g = list(P.nffactor(P(f"t^2-({d})"), H)[0])
    u, v = f.polcoef(1), f.polcoef(0)
    U, V = g.polcoef(1), g.polcoef(0)
    # projective matrix [-a b;1 a] interchanging the roots of both factors
    a = (v - V) / (u - U)
    b = v - a * u
    a = a.lift().polcoef(0)
    b = b.lift().polcoef(0)
    x = a * a + b
    w = sf(int(x.numerator())) * sf(int(x.denominator()))
    r = P(isqrt(int((x / w).numerator()))) / isqrt(int((x / w).denominator()))
    assert r * r * w == x
    return -a, r, w


def inputs():
    cov = json.load(open("covers5.json"))
    i = 0
    for group in json.load(open("covers4.json")):
        for row in group["candidates"]:
            for z in row["lifts"]:
                yield group, row, z, cov[i]
                i += 1
