"""Turn a tangent plane on the companion model and a norm witness into an 8-cover."""

import json

from companion import companion, inputs, twist
from descent import P, curved, det, flat


def field(t):
    def load(v):
        return P(v[0][0]) / v[0][1] + t * P(v[1][0]) / v[1][1]

    def dump(x):
        return [
            [int(u.numerator()), int(u.denominator())]
            for u in [x.lift().polcoef(i) for i in range(2)]
        ]

    return load, dump


def splitting(A, B, g, D):
    # Subtract the unique pencil member making the values at the two vertices zero.
    t = P("x")
    H = det(A, B)
    fac = P.nffactor(P(f"t^2-({D})"), H)[0]
    for r in fac:
        q = P.Mod(t, r)
        v = (A * q + B).matker()[0]
        norm = (v.mattranspose() * A * v)[0]
        z = (-((v.mattranspose() * g * v)[0]) / norm).lift()
        U = g + z.polcoef(0) * A - z.polcoef(1) * B
        if U.matrank() == 2:
            return U, r
    raise ArithmeticError("no tangent product")


def comp():
    P.setrand(1)
    C, row, lift, info = list(inputs())[16]
    F, G, M, l0, k0 = companion(C, row, lift, info)
    a, r, D = twist(F, G, info["dual"][0])
    t = P(f"Mod(t,t^2-({D}))")
    A, B = [curved(lift[q]) for q in ("F", "G")]
    target = F * (a + t * r) + G
    return D, t, target, M, l0, k0, A, B, lift, info


def reconstruct(seed):
    D, t, target, M, l0, k0, A, B, lift, info = comp()
    load, dump = field(t)
    p = P([load(x) for x in seed["plane"]]).Col()
    assert (p.mattranspose() * target**-1 * p)[0] == 0
    g, h = splitting(A, B, curved(M * flat(p * p.mattranspose())), D)
    cross = M * flat((p * l0.mattranspose() + l0 * p.mattranspose()) / 2)
    d = h.poldisc()
    a = g[0, 0]
    X = g[0] / a
    Y = (X * X.mattranspose() - g / a) / d
    b = load(seed["component"])
    Z = Y[1] / b
    assert a * (X * X.mattranspose() - d * Z * Z.mattranspose()) == g
    u, v = [load(x) for x in seed["norm"]]
    m = seed["m"]
    assert u * u - d * v * v == k0 * m * a
    L = u * X + d * v * Z
    V = v * X + u * Z
    return dict(
        D=D,
        F=lift["F"],
        G=lift["G"],
        f=info["form"],
        m=m,
        cross=[dump(x) for x in cross],
        L=[dump(x) for x in L],
        Z=[dump(x) for x in V],
        d=dump(d),
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions are required")
    assert reconstruct(json.load(open("seed8.json"))) == json.load(open("cover8.json"))
    print(
        "Exact reconstruction of the 8-cover from the companion tangent and norm witnesses"
    )
