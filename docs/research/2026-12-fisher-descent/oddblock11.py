"""Exhaust the odd-prime residual spaces on the twice-enlarged entry 16 model."""

from localiso11 import identity, ker, field, N, Z, I, read, save, Random, kernel
from itertools import product
from sympy import primerange


def rank(A, p):
    return N([[int(x) for x in t.entries()] for t in A], p).rank()


def decompose(F, p):
    k = F[0].nrows()
    E = identity(k, p)
    rng = Random(p)

    def linear():
        return sum((rng.randrange(p) * f for f in F), N(k, k, p))

    for _ in range(120):
        A = linear()
        if not A.det():
            continue
        T = A.inv() * linear()
        blocks = []
        for f, d in T.charpoly().factor()[1]:
            C = N(k, k, p)
            for x in reversed(f.coeffs()):
                C = C * T + E * int(x)
            blocks.append(ker(C**d, p))
        if sum(B.nrows() for B in blocks) != k:
            continue
        if max(p ** (B.nrows() - 1) for B in blocks) > 1000000:
            continue
        if N([r for B in blocks for r in B.tolist()], p).rank() != k:
            continue
        if any(
            (B * g * C.transpose()).rank()
            for i, B in enumerate(blocks)
            for C in blocks[:i]
            for g in F
        ):
            continue
        G = [[B * g * B.transpose() for g in F] for B in blocks]
        if sum(rank(t, p) for t in G) != rank(F, p):
            continue
        return blocks, G
    raise ArithmeticError(p)


def lines(F, p):
    n = F[0].nrows()
    if n == 2:
        for M in F:
            if pow((-int(M.det())) % p, (p - 1) // 2, p) == p - 1:
                return []
    rs = [[[int(z) for z in r] for r in g.tolist()] for g in F]
    out = []
    for i in range(n):
        for xs in product(range(p), repeat=i):
            x = xs + (1,) + (0,) * (n - i - 1)
            if all(
                sum(x[j] * x[k] * r[j][k] for j in range(i + 1) for k in range(i + 1))
                % p
                == 0
                for r in rs
            ):
                out.append(x)
    return out


def run():
    forms = [Z(64, 64, [I(x) for x in a]) for a in read("joined_quad16")["forms"]]
    primes = sorted(
        set([442271] + [p for p, _ in read("residual16")["small"] if p > 2])
    )
    result = []
    for p in primes:
        U = kernel(forms, p)
        if U is None:
            continue
        F = [field((U * a * U.transpose()) / p, p) for a in forms]
        blocks, G = decompose(F, p)
        counts = [len(lines(g, p)) for g in G]
        print(p, U.nrows(), [b.nrows() for b in blocks], counts, flush=True)
        result.append(
            [p, [[[int(x) for x in r] for r in B.tolist()] for B in blocks], counts]
        )
    save("oddblock16", result)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError
    run()
