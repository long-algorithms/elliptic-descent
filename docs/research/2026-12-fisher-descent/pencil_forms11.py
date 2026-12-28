"""Use the reduced powers of the parameter to construct sixteen rational equations."""

from fixed11 import setup, compact, read, save, pack, key
from short11 import dual, R, Z
import sys


def forms(i):
    F, u, _ = setup(i, 2)
    C = compact(F, F(0))
    H, J = [[C(u(x)) for x in r] for r in read(f"basis11_{i}_2")["pencil"]]
    E = [C(u([int(j == k) for k in range(8)])) for j in range(8)]
    table = [[(x * y) for y in E] for x in E]
    G = Z([list(map(int, row)) for row in read(f"cubic11_{i}")["powers"]])
    rows = []
    for j in range(64):
        for k in range(j, 64):
            a, b = j // 16, k // 16
            x = table[j % 8][k % 8] * (2 if a == b and j != k else 1)
            t = (j // 8) % 2 + (k // 8) % 2
            l = key(a, b)
            rows.append(
                [0] * (8 * t)
                + (x * J[l]).coords()
                + (x * H[l]).coords()
                + [0] * (16 - 8 * t)
            )
    return R(G) * R(rows).transpose()


def reduce(i):
    T = forms(i)
    L, G = dual(T)
    assert L.det() != 0 and L * T == R(G)
    print(
        "reduced rational forms",
        i,
        max(z.bit_length() for z in G.entries()),
        flush=True,
    )
    save(
        f"quad16_{i}",
        dict(change=pack(L.tolist()), forms=[[str(z) for z in r] for r in G.tolist()]),
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError
    reduce(int(sys.argv[1]))
