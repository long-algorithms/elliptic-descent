"""Approximate scaled LLL on a triangular basis, with exact unimodular updates."""

from block_reduce11 import load, read, save, rows, I, Z, mod
from time import monotonic


def reduce_tri(A, width=64):
    n = A.nrows()
    diag = [A[k, k] for k in range(n)]
    assert all(z > 0 for z in diag)
    assert all(not A[j, k] for j in range(n) for k in range(j))
    # First reduce the tails against the positive diagonal.
    B = A.tolist()
    for j in range(n - 1, -1, -1):
        for k in range(j + 1, n):
            c = (B[j][k] + diag[k] // 2) // diag[k]
            if c:
                for t in range(k, n):
                    B[j][t] -= c * B[k][t]
    B = Z(B)
    sizes = [x.bit_length() - 1 for x in diag]
    D = max(sizes)
    count = max(1, (D + width - 1) // width)
    start = monotonic()
    for step in range(1, count + 1):
        shift = [(count - step) * d // count for d in sizes]
        # Approximate the deformed lattice to 128 fractional bits.
        P = Z([[((x << 128) >> s) for x, s in zip(r, shift)] for r in B.tolist()])
        _, U = P.lll(delta=0.85, transform=True)
        assert abs(U.det()) == 1
        B = U * B
        if step % 10 == 0 or step == count or step == 1:
            print(
                step,
                count,
                max(x.bit_length() for x in B.entries()),
                monotonic() - start,
                flush=True,
            )
    return B.lll()


def run(stem):
    r = read(stem)
    H, L, M = load(r["basis"]), load(r["inverse"]), I(r["M"])
    B = reduce_tri(L.transpose())
    assert not any(mod(B * H.transpose(), M).entries())
    # The determinant and inclusion suffice to identify the dual lattice.
    assert abs(B.det()) == I(r["gain"])
    save(stem + "_dual", rows(B))


if __name__ == "__main__":
    import sys

    if not __debug__:
        raise RuntimeError
    run(sys.argv[1])
