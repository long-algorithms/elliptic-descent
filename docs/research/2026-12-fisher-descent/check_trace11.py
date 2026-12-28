"""Check the final system by polarization over the octic field."""

from trace11 import prep, read, flatten, R, sys
from flint import fmpq as Q


def check(i):
    F, unpack, N, H = prep(i)
    a = read(f"trace11_{i}")
    b = read(f"bal11_{i}")

    def matrix(rows):
        return R([[Q(z[0]) for z in row] for row in rows])

    L = matrix(a["change"])
    W = matrix(b["X"])
    assert L.ncols() == L.nrows() == 8 and L.det() != 0
    assert W.ncols() == W.nrows() == 32 and W.det() != 0
    G = R([[int(z) for z in r] for r in b["forms"]])
    assert G.nrows() == 8 and G.ncols() == 1024
    C = L.inv() * G / 2

    def point(row):
        return [
            N(unpack(row[h : h + 4]), unpack(row[h + 4 : h + 8]))
            for h in range(0, 32, 8)
        ]

    V = list(map(point, W.tolist()))
    for j, x in enumerate(V):
        t = [sum(z * u for z, u in zip(r, x, strict=True)) for r in H]
        for k in range(j + 1):
            z = sum(p * q for p, q in zip(t, V[k], strict=True))
            for l, v in enumerate(flatten(z)):
                assert v == C[l, 32 * j + k] == C[l, 32 * k + j]
    print("verified all 528 pairings", i)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError
    check(int(sys.argv[1]))
