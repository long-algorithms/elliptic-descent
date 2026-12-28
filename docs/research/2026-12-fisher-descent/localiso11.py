"""Find totally isotropic spaces of simultaneous restricted polar forms at odd primes."""

from block_reduce11 import read, I, Z, mod, save, rows
from shrink11 import kernel
from flint import nmod_mat as N
from random import Random
from sympy.ntheory import sqrt_mod


def field(A, p):
    return N([[int(x % p) for x in r] for r in A.tolist()], p)


def ker(A, p):
    B, d = A.nullspace()
    return N(
        d, A.ncols(), [int(B[i, j]) for j in range(d) for i in range(A.ncols())], p
    )


def identity(k, p):
    return N([[int(i == j) for i in range(k)] for j in range(k)], p)


def isotropic(Q, p, rng):
    n = Q.nrows()
    W = identity(n, p)
    L = []
    while W.nrows():
        T = W * Q * W.transpose()
        R = ker(T, p)
        if R.nrows():
            L.extend((R * W).tolist())
            piv = R.rref()[0]
            omit = {next(i for i, x in enumerate(r) if x) for r in piv.tolist()}
            W = N(
                W.nrows() - len(omit),
                n,
                [int(x) for j, r in enumerate(W.tolist()) if j not in omit for x in r],
                p,
            )
            continue
        if W.nrows() == 1:
            break
        for _ in range(100):
            X = N(2, W.nrows(), [rng.randrange(p) for _ in range(2 * W.nrows())], p) * W
            if X.rank() != 2:
                continue
            G = X * Q * X.transpose()
            a, b, c = int(G[0, 0]), int(G[1, 0]), int(G[1, 1])
            t = sqrt_mod((b * b - a * c) % p, p)
            if t is None:
                continue
            v = N([[1, 0] if a == 0 else [int(t) - b, a]], p) * X
            P = ker(v * Q * W.transpose(), p) * W
            # v is in the radical of the next restriction.
            W = P
            break
        else:
            break
    return N(len(L), n, [int(x) for r in L for x in r], p)


def run():
    F = [Z(64, 64, [I(x) for x in a]) for a in read("checkedjoin16_balanced")["forms"]]
    out = []
    for p in [
        442271,
        84659,
        53,
        89,
        59,
        47,
        23,
        17,
        11,
        7,
        5,
        3,
        61,
        79,
        139,
        2069,
        5981,
    ]:
        U = kernel(F, p)
        k = U.nrows()
        M = [field((U * a * U.transpose()) / p, p) for a in F]
        rng = Random(p)

        def generic():
            return sum((A * rng.randrange(p) for A in M), N(k, k, p))

        for _ in range(64):
            A = generic()
            if A.det():
                break
        else:
            continue
        T = [A.inv() * m for m in M]
        assert all(a * b == b * a for a in T for b in T)
        E = identity(k, p)
        spaces = [E]
        for t in T:
            roots = [int(a) for a, _ in t.charpoly().roots()]
            new = []
            for V in spaces:
                for a in roots:
                    H = ker((t - E * a) * V.transpose(), p)
                    if H.nrows():
                        new.append(H * V)
            spaces = new
        B = []
        for V in spaces:
            J = isotropic(V * A * V.transpose(), p, rng)
            if J.nrows():
                B.extend((J * V).tolist())
        print(p, k, [V.nrows() for V in spaces], len(B), flush=True)
        if B:
            Y = N(B, p) * field(U, p)
            assert Y.rank() == len(B)
            Z0 = Z([[int(x) for x in row] for row in Y.tolist()])
            for a in F:
                C = Z0 * a
                assert not any(mod(C, p).entries())
                assert not any(mod(C * Z0.transpose(), p * p).entries())
            out.append([p, rows(Z0)])
    save("isotropic16", out)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError
    run()
