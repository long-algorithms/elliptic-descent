"""Check the reduced equations blockwise without the power-basis implementation."""

from fixed11 import setup, read, Q, key
from quartic11 import flatten
from flint import fmpq_mat as R, fmpz_mat as Z, fmpz
import sys


def verify(i):
    F, u, _ = setup(i, 2)
    E = [u([int(j == k) for k in range(8)]) for j in range(8)]
    a = read(f"cubic11_{i}")
    b = read(f"quad16_{i}")

    def matrix(r):
        return R([[Q(x[0]) for x in row] for row in r])

    W = R([[Q(x) for x in row] for row in a["powers"]])
    L = matrix(a["change"])
    V = matrix(b["change"])
    assert L.det() and V.det()

    def mult(x):
        return R([flatten(z * x) for z in E]).transpose()

    blocks = [R([row[j : j + 8] for row in W.tolist()]) for j in range(0, 32, 8)]
    assert R([r[:16] for r in W.tolist()]) == L
    f = read(f"small_fac11_{i}_2")[0]
    r, s, h = [u(f[j]) for j in (6, 7, 9)]
    A, B = mult(s - r * h), mult(-2 * h)
    for d in [0, 1]:
        assert blocks[d] * A + blocks[d + 1] * B == blocks[d + 2]
    P = [V * C for C in blocks]
    Z0 = R([flatten(x * y) for x in E for y in E]).transpose()
    H, J = [[mult(u(t)) for t in row] for row in read(f"basis11_{i}_2")["pencil"]]
    G = Z([[fmpz(x) for x in row] for row in b["forms"]])
    assert G.nrows() == 16 and G.ncols() == 2080
    n = 0
    for j in range(8):
        for k in range(j, 8):
            idx = key(j // 2, k // 2)
            d = (j % 2) + (k % 2)
            M = (P[d] * J[idx] + P[d + 1] * H[idx]) * Z0
            for t in range(8):
                for w in range(8):
                    x, y = 8 * j + t, 8 * k + w
                    if x > y:
                        continue
                    l = x * (129 - x) // 2 + y - x
                    scale = 2 if x != y and j // 2 == k // 2 else 1
                    assert all(M[m, 8 * t + w] * scale == G[m, l] for m in range(16))
                    n += 1
    assert n == 2080
    print("all 33280 coefficients and both transformations verified", i)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError
    verify(int(sys.argv[1]))
