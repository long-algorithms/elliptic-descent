"""Independent terminal test on the second Fisher 12 graph lattice."""

from terminal11 import check, matrix, Z, I, read, prod
from joinlayers12 import generators
from math import isqrt


def run():
    d = read("maximal12")
    G = [Z(64, 64, list(map(I, r))) for r in d["forms"]]
    assert len(G) == 16
    B = matrix(read("checkedjoin12_dual"))
    C = matrix(d["dual"])
    N, q = B.transpose().inv().numer_denom()
    D = (N * C.transpose()) / q
    assert B.transpose() * D == C.transpose()
    gain = 1
    for m, A, g in generators(B):
        assert all(z % m == 0 for z in (A * D).entries())
        gain *= g
    assert (
        abs(D.det()) == gain and abs(C.det()) == I(read("checkedjoin12")["gain"]) * gain
    )
    for T, r in zip(G, read("quad16_12")["forms"], strict=True):
        assert T == T.transpose() and all(not T[i, i] % 2 for i in range(64))
        R = C.transpose() * T * C
        assert len(r) == 2080 and all(
            R[i, j] == I(r[i * 64 - i * (i + 1) // 2 + j]) * (1 + (i == j))
            for i in range(64)
            for j in range(i, 64)
        )
    print("index and all original coefficients verified", flush=True)
    large = [(I(m), r) for m, r in read("largerows12") if m != "203659" and r > 0]
    assert [(m.bit_length(), k) for m, k in large] == [(158, 16), (1506, 6), (7924, 24)]
    order = prod(m**k for m, k in large)
    assert order.gcd(gain) == 1
    first = order
    for p, dims in read("smallrows12"):
        assert all(p % a for a in range(2, isqrt(p) + 1))
        first *= I(p) ** sum(dims)
        order *= I(p) ** check(G, p)
    print(
        "first and final polar indices in bits",
        first.bit_length(),
        order.bit_length(),
        flush=True,
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError
    run()
