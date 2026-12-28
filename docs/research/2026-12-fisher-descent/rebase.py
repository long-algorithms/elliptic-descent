"""Recover the integral system modulo a large prime and certify the identities over Z."""

from block_reduce11 import Z, I, save, rows, load, read
from primeblock11 import eye
from flint import fmpz_mod_ctx, fmpz_mod_mat as M
import sys


def get(i):
    s = read(f"maximal{i}")
    C = load(s["dual"])
    F = Z(16, 4096, [I(x) for r in s["forms"] for x in r])
    assert all(Z(64, 64, r).transpose() == Z(64, 64, r) for r in F.tolist())
    W = load(read(f"rebase{i}")["W"])
    B = load(read(f"rebasedual{i}"))
    assert abs(B.det()) == abs(W.det()) ** 7
    return W, B, C, F


def find(W, B, F, n):
    p = I(2) ** n - 1
    assert p.gcd(B.det()) == 1
    L = fmpz_mod_ctx(p)
    D = M(B, L).inv()
    assert D * M(B, L) == M(eye(64), L)
    Y = M(W, L) * M(F, L)

    def lift(t):
        v = I(int(t))
        return v if v <= p // 2 else v - p

    T = [
        Z(64, 64, [lift(x) for x in (D.transpose() * M(64, 64, r, L) * D).entries()])
        for r in Y.tolist()
    ]
    size = max(x.bit_length() for g in T for x in g.entries())
    print("reconstruction", n, size, flush=True)
    return T, size


def run(i):
    W, B, C, F = get(i)
    for n in [521, 1279, 2203, 4423, 9689]:
        T, size = find(W, B, F, n)
        if size < n - 1:
            break
    else:
        raise ArithmeticError
    assert len(T) == 16
    assert all(
        g == g.transpose() and all(not g[j, j] % 2 for j in range(64)) for g in T
    )
    V = B * C
    assert abs(V.det()) == abs(B.det() * C.det())
    print("total index", abs(V.det()).bit_length(), flush=True)
    doc = dict(
        dual=rows(V), change=rows(W), forms=[[str(x) for x in g.entries()] for g in T]
    )
    save(f"trialrebase{i}", doc)
    pairs = [a * 64 + b for a in range(64) for b in range(a, 64)]
    X = W * Z([[r[j] for j in pairs] for r in F.tolist()])
    for j, g in enumerate(T):
        G = B.transpose() * g * B
        data = G.entries()
        assert all(data[t] == X[j, h] for h, t in enumerate(pairs))
        print("verified", j, flush=True)
    save(f"reducedsystem{i}", doc)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError
    run(int(sys.argv[1]))
