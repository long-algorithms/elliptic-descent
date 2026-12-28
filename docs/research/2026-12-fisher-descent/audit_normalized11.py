"""Use regular representations and the companion scalar for an independent replay."""

from audit_point11 import ring, Q, R, read
from quartic9 import IJ
import star_check as sc


def check():
    n = ring(12)
    k = sc.L(*read("star_12")["c"]) * sc.j / sc.contents()
    scale = n([k.a, k.b] + [0] * 6)
    raw = read("norm_point11_12")
    assert len(raw) == 1
    x, y, t = map(n, raw[0])
    assert t.rank() == 8
    H = [scale * n(z) for z in read("rank11_12")]
    a, b, c = H[0], H[1], H[4]
    assert x * (a * x + b * y) + y * (b * x + c * y) == t * t
    # Each change is to a single rational coordinate of the stored projective representative.
    for j in range(8):
        e = n([int(i == j) for i in range(8)])
        assert (2 * (a * x + b * y) + a * e) * e != R(8, 8)
        assert (2 * (b * x + c * y) + c * e) * e != R(8, 8)
        assert (2 * t + e) * e != R(8, 8)
    f = [n(z + [0] * 4) for z in read("small_fac11_12_0")[0]]
    uz = n([0] * 4 + read("small_fx11_12_0")[0][0])
    r = f[6] + uz
    D = r * r - 4 * (f[7] + uz * f[9])
    A, S = [list(map(n, row)) for row in read("normalized11_12")]
    assert len(A) == len(S) == 4
    assert (A[0] * S[1] - A[1] * S[0]).rank() == 8
    assert A[0] * x + A[1] * y == t and S[0] * x + S[1] * y == R(8, 8)
    for (i, j), B in zip(IJ, H, strict=True):
        assert A[i] * A[j] - B == D * S[i] * S[j]
    print(
        "checked companion scale, point, 24 perturbations, rank and all ten identities"
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    check()
