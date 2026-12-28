"""Use prime and quadratic eigenspaces to discover local enlargements on entry 12."""

from localiso11 import ker, identity, isotropic, N, field, kernel, Random
from block_reduce11 import Z, I, mod, hnf, read, load, save, rows, data
from primeblock11 import eye
from finalsmall11 import two
from quadiso11 import search
from math import prod


def split(U, M, p):
    k = U.nrows()
    rng = Random(p)

    def generic():
        return sum((A * rng.randrange(p) for A in M), N(k, k, p))

    for _ in range(64):
        A = generic()
        if A.det():
            break
    else:
        return None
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
    if B:
        return N(B, p) * field(U, p)


def local(F, p):
    n = 64
    H = eye(n)
    steps = []
    prec = 28
    while True:
        U = kernel(F, p)
        if U is None:
            break
        if p == 2:
            V = two(F, U)
            if V is None:
                break
        else:
            M = [field((U * A * U.transpose()) / p, p) for A in F]
            Y = split(U, M, p)
            if Y is None:
                Y = search(p, U, M, Random(p))
            if not Y.nrows():
                break
            V = Z([[int(x) for x in r] for r in Y.tolist()])
        assert field(V, p).rank() == V.nrows()
        B = hnf(Z(V.tolist() + (eye(n) * p).tolist()))
        assert prod(B[i, i] for i in range(n)) == p ** (n - V.nrows())
        prec -= 2
        assert prec >= 3
        F = [mod((B * A * B.transpose()) / (p * p), I(p) ** prec) for A in F]
        if p == 2:
            assert all(not A[i, i] % 2 for A in F for i in range(n))
        steps.append(V.nrows())
        H = B * H
    print(p, steps, U.nrows() if U is not None else 0, flush=True)
    return steps, hnf(H)


def run():
    F = data(12)
    A = [(I(m), load(r)) for m, r in read("checkedprimes12") + read("blocks12big")]
    out = []
    for p, dims in read("smallrows12"):
        if not dims:
            continue
        n, K = next(((m, H) for m, H in A if m % p == 0), (I(1), eye(64)))
        G = [
            mod((K * mod(T, n * n * I(p) ** 28) * K.transpose()) / (n * n), I(p) ** 28)
            for T in F
        ]
        steps, H = local(G, p)
        if steps:
            out.append([p, steps, rows(H * K), str(n)])
    save("localiso12", out)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError
    run()
