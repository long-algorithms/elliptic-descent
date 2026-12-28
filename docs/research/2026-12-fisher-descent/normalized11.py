"""Entry 12, model zero. Check the conic point and normalize the transferred tangent."""

from local11 import basis, read, Q
from wedge11 import comb, save, pack
from quartic9 import key
from quartic11 import bits
from scale11 import multiplier


def normalized():
    E = basis(12)

    def n(row):
        return comb(list(map(Q, row)) + [Q(0)] * (8 - len(row)), E)

    x, y, t = map(n, read("norm_point11_12")[0])
    R = list(map(n, read("rank11_12")))
    a, b, c = R[0], R[1], R[4]
    k = multiplier(E)
    assert t != 0 and k * (a * x * x + 2 * b * x * y + c * y * y) == t * t
    f = list(map(n, read("small_fac11_12_0")[0]))
    u = n(read("small_fx11_12_0")[0][0])
    w = f[6] + E[4] * u
    delta = w * w - 4 * (f[7] + E[4] * u * f[9])
    disc = b * b - a * c
    d = (disc / delta).sqrt()
    assert d * d * delta == disc != 0
    A = []
    S = []
    for i in range(4):
        r, s = R[i], R[key(1, i)]
        p = (b * s - c * r) / disc
        q = (b * r - a * s) / disc
        assert a * p + b * q == r and b * p + c * q == s
        A.append(k * (x * r + y * s) / t)
        S.append(k * d * (x * q - y * p) / t)
    assert x * A[0] + y * A[1] == t and x * S[0] + y * S[1] == 0
    assert A[0] * S[1] - A[1] * S[0] == k * d
    for i in range(4):
        for j in range(i, 4):
            assert A[i] * A[j] - delta * S[i] * S[j] == k * R[key(i, j)]
    print("verified point and ten normalized coefficients", bits([A, S]), flush=True)
    return A, S


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    save("normalized11_12", pack(normalized()))
