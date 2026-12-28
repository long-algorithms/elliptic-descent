"""Check the final identities using only the original 16 forms, the certificate and base data."""

from flint import fmpz as I, fmpz_mat as Z
from audit_block11 import read
import sys


def matrix(A):
    return Z([list(map(I, r)) for r in A])


def expected(i):
    if i == 12:
        c, b = [I(m) for m, k in read("largerows12") if k in (6, 24)]
        assert (c.bit_length(), b.bit_length()) == (1506, 7924)
    else:
        assert i == 16
        a = [I(x) for x in read("idxparts")][4:]
        c, b = [x.root(3) for x in a]
        assert [c**3, b**3] == a and (c.bit_length(), b.bit_length()) == (2163, 2600)
    assert c.gcd(b) == 1
    return c * b**4, c * b


def audit(i, stem="reducedsystem"):
    doc = read(stem + str(i))
    V = matrix(doc["dual"])
    W = matrix(doc["change"])
    assert (V.nrows(), V.ncols(), W.nrows(), W.ncols()) == (64, 64, 16, 16)
    gain, support = expected(i)
    extra = I(1)
    if stem in ("square_final", "integral_final"):
        assert (stem, i) in (("square_final", 12), ("integral_final", 16))
        old = read(f"balanced_system{i}")
        step = read(f"compact_map{i}")
        X, Y = matrix(step["dual"]), matrix(step["change"])
        assert V == X * matrix(old["dual"]) and W == Y * matrix(old["change"])
        extra = abs(Y.det())
        assert extra == (
            1 if i == 12 else I("945177546464245131976571700746649600000000000")
        )
    assert abs(W.det()) == gain * extra
    index = abs(V.det())
    assert index > 0 and index % (gain**7) == 0
    print(
        "variable and equation index bits",
        index.bit_length(),
        (gain * extra).bit_length(),
        flush=True,
    )
    base = matrix(read(f"quad16_{i}")["forms"])
    assert base.nrows() == 16 and base.ncols() == 2080
    F = W * base
    assert len(doc["forms"]) == 16
    common = support
    for h, row in enumerate(doc["forms"]):
        T = Z(64, 64, list(map(I, row)))
        assert T == T.transpose() and all(T[j, j] % 2 == 0 for j in range(64))
        if common > 1:
            common = T.det().gcd(common)
        G = V.transpose() * T * V
        l = 0
        for a in range(64):
            for b in range(a, 64):
                assert G[a, b] == F[h, l] * (1 + (a == b))
                l += 1
        assert l == 2080
        print("checked", h, "remaining support bits", common.bit_length(), flush=True)
    assert common == 1
    print(
        "all 33280 coefficients passed and no polar cokernel on the two bases",
        flush=True,
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError
    audit(int(sys.argv[1]), *sys.argv[2:])
