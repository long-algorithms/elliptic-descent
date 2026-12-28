"""Verify original polar identities, local generator inclusion, and exact index."""

from audit_block11 import read, I, Z
from math import prod


def matrix(rows):
    return Z([list(map(I, r)) for r in rows])


def verify(start="checkedjoin16_balanced", witness="isotropic16", end="joined_iso16"):
    old = matrix(read(start)["dual"])
    doc = read(end)
    new = matrix(doc["dual"])
    # The old-to-new coordinate map E=old^(-T) new^T carries row coordinates.
    # Given both inverse transformations we can verify its integrality directly.
    N, d = old.transpose().inv().numer_denom()
    E = (N * new.transpose()) / d
    assert old.transpose() * E == new.transpose()
    terms = read(witness)
    for p, rs in terms:
        assert all(x % p == 0 for x in (matrix(rs) * E).entries())
    g = prod(I(p) ** len(r) for p, r in terms)
    assert abs(E.det()) == g
    assert abs(new.det()) == abs(old.det()) * g
    n = 64
    assert len(doc["forms"]) == 16
    for a, r in zip(doc["forms"], read("quad16_16")["forms"], strict=True):
        T = Z(n, n, list(map(I, a)))
        assert T == T.transpose() and all(T[i, i] % 2 == 0 for i in range(n))
        A = new.transpose() * T * new
        assert len(r) == 2080 and all(
            A[i, j] == I(r[i * n - i * (i + 1) // 2 + j]) * (2 if i == j else 1)
            for i in range(n)
            for j in range(i, n)
        )
    print("local inclusion, determinant and all original coefficients verified")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError
    verify()
