"""Reconstruct two totally isotropic triples for the rational transfer of D."""

from math import gcd
from flint import fmpz_mat as Z
from rebuild_plane2 import p, par, isotropic
from ternary12 import transfers, check, read, inputs, verify, restriction


def kernel(M):
    H, T = M.transpose().hnf(transform=True)
    k = H.nrows() - H.rank()
    assert k > 0
    return Z(T.tolist()[-k:]).lll().transpose()


def border(F, s):
    d = int(F.det())
    a = int(par(F).matadjoint()[8, 8])
    g = gcd(a, d)
    u = abs(d // g)
    P = (-a // g) % u + 438 * u
    b = int(p.sqrt(p.Mod((-s * pow(d // g, -1, P)) % P, P)).lift())
    c = (s + b * b * (d // g)) // P
    h = (g * P + a) // d
    G = Z(
        [row + [int(i == 8), 0] for i, row in enumerate(F.tolist())]
        + [[int(i == 8) for i in range(10)] + [h, b], [0] * 10 + [b, c]]
    )
    assert int(G.det()) == s * g
    return G


def triple(F, s):
    G = border(F, s)
    X = isotropic(G)
    if X.ncols() < 4:
        return None
    if X.ncols() == 4:
        # Remove the radical of the restriction to the orthogonal complement.
        U = kernel(X.transpose() * G)
        V = U.transpose() * G * U
        assert V.rank() == 4
        _, T = V.hnf(transform=True)
        J = U * Z(T.tolist()[:4]).transpose()
        v = J * isotropic(J.transpose() * G * J)
        X = Z([a + b for a, b in zip(X.tolist(), v.tolist(), strict=True)])
    assert X.rank() == X.ncols() == 5 and X.transpose() * G * X == Z(5, 5)
    Y = Z(X.tolist()[:-2]) * kernel(Z(X.tolist()[-2:]))
    return kernel(kernel(Y.transpose()).transpose())


def run():
    _, B = verify(*inputs())
    _, D = check(B, read("plane2_12"))
    (_, _), (F, _) = transfers(D)
    for t in (59, 103):
        p.setrand(1)
        if t == 103:
            # Reproduce the two preceding qfsolve calls in the search.
            for j in (69, 93):
                assert triple(F, -j) is None
        X = triple(F, -t)
        rows = [[int(x) for x in row] for row in X.tolist()]
        restriction(D, rows)
        print(t, "matches archive", rows == read(f"ternary12_{t}"), flush=True)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    run()
