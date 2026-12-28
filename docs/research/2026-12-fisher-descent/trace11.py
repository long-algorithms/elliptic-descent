"""Primitive system of rational quadratic equations for a point on a fixed quadric."""

from fixed11 import setup, read, extend, pack, save, det
from quartic11 import flatten, IJ
from short11 import dual, R, Z
import sys


def prep(i):
    F, unpack, old = setup(i, 0)
    N = extend(F, old)
    T = [unpack(x) for x in read(f"small_fac11_{i}_0")[0]]
    u, g, a, b = map(unpack, read(f"small_fx11_{i}_0")[0])
    h = T[9]
    lam = N(-h.bar(), g)
    H, J = read(f"basis11_{i}_0")["pencil"]
    q = [lam * unpack(r).bar() + N(unpack(s).bar()) for r, s in zip(H, J, strict=True)]
    A = [[N(0) for j in range(4)] for k in range(4)]
    for t, (j, k) in zip(q, IJ, strict=True):
        A[j][k] = A[k][j] = t if j == k else t / 2
    disc = N(T[6], u) * N(T[6], u) - 4 * N(T[7], u * h)
    assert det(A) == disc * N(a, b) * N(a, b) != 0
    return F, unpack, N, A


def system(i):
    F, unpack, N, A = prep(i)
    e = [unpack([int(h == k) for k in range(4)]) for h in range(4)]
    base = [N(x) for x in e] + [N(F(0), x) for x in e]
    table = [[x * y for y in base] for x in base]
    C = []
    for j in range(32):
        for k in range(j, 32):
            v = A[j // 8][k // 8] * table[j % 8][k % 8]
            C.append(flatten(v if j == k else 2 * v))
    T = R(C).transpose()
    L, G = dual(T)
    assert L * T == R(G) and L.det() != 0
    print("primitive system", i, max(t.bit_length() for t in G.entries()), flush=True)

    def matrix(r):
        P = Z(32, 32)
        v = iter(r)
        for j in range(32):
            for k in range(j, 32):
                P[j, k] = P[k, j] = next(v) * (2 if j == k else 1)
        return P

    rows = [matrix(r) for r in G.tolist()]
    print("determinant bits", [p.det().bit_length() for p in rows], flush=True)
    assert all(p.det() != 0 for p in rows)
    save(
        f"trace11_{i}",
        dict(change=pack(L.tolist()), forms=[[str(t) for t in r] for r in G.tolist()]),
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError
    system(int(sys.argv[1]))
