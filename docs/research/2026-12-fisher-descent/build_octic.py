"""Recover integral relations and a primitive integral projection by exact elimination."""

from audit_octic import ratios, check, Mat, json
from descent import P, mat


def model(space, o):
    matrices, U = ratios(space, o)
    T = Mat([r for M in matrices for r in M.tolist()])
    B = U.tolist() + [[0] * 4 for _ in range(T.nrows() - U.nrows())]
    G, n = Mat([r + u for r, u in zip(T.tolist(), B)]).rref()
    assert n == 16
    R = mat([[P(str(x)) for x in row] for row in G.tolist()[:16]])
    L = P.matconcat(list(R)[:36])
    A = P.matconcat(list(R)[36:])
    K = mat([list(r / r.content()) for r in L.mattranspose()]).matkerint()
    K = K * K.qflll()
    # Eliminate denominators in the quotient by the saturated relation lattice.
    Z = K.mattranspose().matkerint().mattranspose()
    X = Z * L.matinverseimage(A)
    X = X / X.content()
    V = P.matconcat([Z.matsolvemod(0, x) for x in X])
    V -= K * ((K.mattranspose() * K) ** -1 * K.mattranspose() * V).round()
    assert Z * V == X
    return dict(quadrics=K.mattranspose().python(), map=V.mattranspose().python())


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions are required")
    space, o = [json.load(open(n)) for n in ("tspace.json", "cover8.json")]
    data = model(space, o)
    check(space, o, data)
    json.dump(data, open("rebuilt-octic.json", "w"))
