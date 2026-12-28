"""Check the point and its tangent by rational multiplication matrices only."""

from pencil9 import read
from quartic9 import IJ
from flint import fmpq as Q, fmpq_mat as R


def block(a, b, h):
    return R(
        [u + v for u, v in zip(a.tolist(), b.tolist())]
        + [u + v for u, v in zip((b * h).tolist(), a.tolist())]
    )


def ring(i):
    doc = read(f"dlfour{i}_1")
    k = R([[doc["D"]]])

    def l(v):
        return block(R([[Q(v[0])]]), R([[Q(v[1])]]), k)

    d = l([Q(*x) for x in doc["d"]])

    def m(v):
        return block(l(v[:2]), l(v[2:]), d)

    D = m(sum(read(f"pencil9_{i}")["0"]["factor"][2], []))

    def n(v):
        assert len(v) == 8
        return block(m(v[:4]), m(v[4:]), D)

    return n


def check(i=12):
    n = ring(i)

    def star(t):
        return [Q(s) * (-1 if j >= 2 else 1) for j, s in enumerate(t)]

    h = star(read(f"small_fac11_{i}_0")[0][9])
    g = list(map(Q, read(f"small_fx11_{i}_0")[0][1]))
    lam = n([-z for z in h] + g)
    A, B = read(f"basis11_{i}_0")["pencil"]
    P = [n(z) for z in read(f"point11_{i}")[0]]
    assert len(P) == 4 and any(bool(x.det()) for x in P)
    G = [[None] * 4 for _ in range(4)]
    for (a, b), x, y in zip(IJ, A, B, strict=True):
        G[a][b] = G[b][a] = (lam * n(star(x) + [0] * 4) + n(star(y) + [0] * 4)) / (
            1 + (a != b)
        )
    t = [sum((x * y for x, y in zip(row, P)), R(8, 8)) for row in G]
    assert any(bool(u.det()) for u in t)
    assert sum((x * y for x, y in zip(t, P)), R(8, 8)) == R(8, 8)
    S = R([sum([A.tolist()[j] for A in row], []) for row in G for j in range(8)])
    assert S.rank() == 32
    for a, b in [(j, k) for j in range(4) for k in range(8)]:
        delta = n([int(y == b) for y in range(8)])
        assert 2 * delta * t[a] + delta * delta * G[a][a] != R(8, 8)
    print("point, tangent and 32 single-coordinate perturbations verified")
    return [z.tolist()[0] for z in t]


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError
    check()
