"""Successive local enlargements and terminal block tests at small primes."""

from oddblock11 import decompose, lines
from localiso11 import N, field, Z, I, kernel, read, save, rows, mod
from primeblock11 import eye, hnf
from math import prod


def odd(F, U, p):
    G = [field((U * A * U.transpose()) / p, p) for A in F]
    blocks, groups = decompose(G, p)
    selected = []
    for V, Q in zip(blocks, groups):
        bases = []
        for x in lines(Q, p):
            if bases and N(bases + [x], p).rank() == len(bases):
                continue
            if (
                all(not (N([x], p) * A * N(bases, p).transpose()).rank() for A in Q)
                if bases
                else True
            ):
                bases.append(x)
        if bases:
            selected.extend((N(bases, p) * V).tolist())
    if not selected:
        return
    B = N(selected, p) * field(U, p)
    return Z([[int(x) for x in r] for r in B.tolist()])


def characters(G, scale):
    return kernel([Z([[A[i, i] // scale for i in range(A.nrows())] for A in G])], 2)


def two(F, U):
    Q = [(U * A * U.transpose()) / 2 for A in F]
    V = characters(Q, 1)
    if V is None:
        return
    G = [V * A * V.transpose() for A in Q]
    R = kernel(G, 2)
    if R is not None:
        D = characters([R * A * R.transpose() for A in G], 2)
        if D is not None:
            return mod(D * R * V * U, 2)
    print("binary problem", V.nrows(), flush=True)
    from binary11 import select

    B = select(G)
    if B is not None:
        return mod(B * V * U, 2)


def local(G, p):
    n = 64
    prec = 32
    F = [mod(A, I(p) ** prec) for A in G]
    H = eye(n)
    steps = []
    while True:
        U = kernel(F, p)
        if U is None:
            break
        V = two(F, U) if p == 2 else odd(F, U, p)
        if V is None:
            break
        assert field(V, p).rank() == V.nrows()
        print("step", p, U.nrows(), V.nrows(), flush=True)
        M = hnf(Z(V.tolist() + (eye(n) * p).tolist()))
        assert prod(M[k, k] for k in range(n)) == p ** (n - V.nrows())
        prec -= 2
        assert prec >= 3
        F = [mod(((M * A) * M.transpose()) / (p * p), I(p) ** prec) for A in F]
        assert (
            all(all(not A[i, i] % 2 for i in range(n)) for A in F) if p == 2 else True
        )
        H = M * H
        steps.append(V.nrows())
    print("end", p, steps, 0 if U is None else U.nrows(), flush=True)
    return steps, hnf(H)


def run():
    F = [Z(64, 64, [I(x) for x in a]) for a in read("joined_quad16")["forms"]]
    out = []
    for p in [2, 7, 11, 17, 23, 59, 61, 89, 2069, 5981, 442271]:
        k, H = local(F, p)
        if k:
            out.append([p, k, rows(H)])
    save("maxlocal16", out)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError
    run()
