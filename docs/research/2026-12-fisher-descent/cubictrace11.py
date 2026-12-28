"""Model-two fixed quadric via powers through degree three of the pencil parameter."""

from fixed11 import setup, compact, read, save, pack
from short11 import dual, R
import sys


def prep(i):
    F, u, _ = setup(i, 2)
    C = compact(F, F(0))
    _, _, _, _, _, _, r, s, _, h, _ = [C(u(v)) for v in read(f"small_fac11_{i}_2")[0]]
    e = [C(u([int(j == k) for k in range(8)])) for j in range(8)]
    # lambda^2 = A + B lambda
    A = s - r * h
    B = -2 * h
    powers = [(C(1), C(0)), (C(0), C(1)), (A, B), (A * B, A + B * B)]
    T = R(
        [(x * t).coords() + (y * t).coords() for x, y in powers for t in e]
    ).transpose()
    L, G = dual(T)
    assert L.det() and L * T == R(G)
    save(
        f"cubic11_{i}",
        dict(change=pack(L.tolist()), powers=[[str(z) for z in r] for r in G.tolist()]),
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError
    prep(int(sys.argv[1]))
