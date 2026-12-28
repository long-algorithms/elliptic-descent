"""Search the quadratic primary components left by the prime-field eigenvector test."""

from localiso11 import (
    ker,
    identity,
    field,
    N,
    I,
    Z,
    read,
    save,
    rows,
    mod,
    Random,
    sqrt_mod,
    kernel,
)


def root(a, b, d, p):
    if not b:
        r = sqrt_mod(a, p)
        if r is not None:
            return int(r), 0
        return 0, int(sqrt_mod(a * pow(d, -1, p) % p, p))
    n = sqrt_mod((a * a - d * b * b) % p, p)
    if n is None:
        return None
    for h in (int(n), -int(n)):
        r = sqrt_mod((a + h) * pow(2, -1, p) % p, p)
        if r:
            r = int(r)
            s = b * pow(2 * r, -1, p) % p
            assert (r * r + d * s * s - a) % p == 0 and (2 * r * s - b) % p == 0
            return r, s
    return None


def search(p, U, M, rng):
    k = U.nrows()

    def generic():
        return sum((a * rng.randrange(p) for a in M), N(k, k, p))

    A = generic()
    while not A.det():
        A = generic()
    op = [A.inv() * a for a in M]
    E = identity(k, p)
    assert all(a * b == b * a for a in op for b in op)
    found = []

    def accept(X):
        if not X.nrows():
            return
        if not all((X * g * X.transpose()).rank() == 0 for g in M):
            return
        if found:
            P = N(found, p)
            if not all((X * g * P.transpose()).rank() == 0 for g in M):
                return
        for x in X.tolist():
            if N(found + [x], p).rank() > len(found):
                found.append(x)

    for _ in range(4):
        T = A.inv() * generic()
        for f, e in T.charpoly().factor()[1]:
            if f.degree() != 2 or e < 2:
                continue
            a = (-int(f[1]) * pow(2, -1, p)) % p
            d = (a * a - int(f[0])) % p
            L = T - E * a
            W = ker(L * L - E * d, p)
            n = W.nrows()
            if n < 2:
                continue

            def q(X, Y):
                return (
                    int((X * A * Y.transpose())[0, 0]),
                    int((X * A * L * Y.transpose())[0, 0]) * pow(d, -1, p) % p,
                )

            def mul(x, y):
                a, b = x
                c, h = y
                return (a * c + d * b * h) % p, (a * h + b * c) % p

            def act(v, c):
                return v * c[0] + (v * L.transpose()) * c[1]

            for trial in range(12):
                B = N(2, n, [rng.randrange(p) for _ in range(2 * n)], p) * W
                X, Y = [N([z], p) for z in B.tolist()]
                u, v, w = q(X, X), q(X, Y), q(Y, Y)
                if u == (0, 0):
                    Z0 = X
                else:
                    t, h = mul(v, v)
                    s, r = mul(u, w)
                    R = root((t - s) % p, (h - r) % p, d, p)
                    if R is None:
                        continue
                    Z0 = act(X, ((R[0] - v[0]) % p, (R[1] - v[1]) % p)) + act(Y, u)
                if not Z0.rank():
                    continue
                accept(N(Z0.tolist() + (Z0 * L.transpose()).tolist(), p))
    return N(found, p) * field(U, p) if found else N(0, 64, p)


def run():
    F = [Z(64, 64, [I(x) for x in a]) for a in read("joined_iso16")["forms"]]
    out = []
    for p in [442271, 59, 47, 7, 5, 2069, 89, 23, 17, 11, 61, 5981]:
        U = kernel(F, p)
        G = [field((U * a * U.transpose()) / p, p) for a in F]
        X = search(p, U, G, Random(p))
        print(p, U.nrows(), X.nrows(), flush=True)
        if X.nrows():
            assert X.rank() == X.nrows()
            V = Z([[int(y) for y in r] for r in X.tolist()])
            for A in F:
                C = V * A
                assert not any(mod(C, p).entries())
                assert not any(mod(C * V.transpose(), p * p).entries())
            out.append([p, rows(V)])
    save("quadiso16", out)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError
    run()
