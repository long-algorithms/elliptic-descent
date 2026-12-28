"""Direct check of the small equations on the previous intersection, without LLL."""

from quartic9 import mons, key, IJ
from quartic11 import read, inputs, arguments
from fixed11 import setup
from itertools import product
from compact11 import convert


def span(rows):
    """Return echelon rows with pivot positions and the dependencies."""
    F = type(rows[0][0])
    pivots = []
    relations = []
    n = len(rows)
    for i, r in enumerate(rows):
        z = r + [F(int(j == i)) for j in range(n)]
        for j, b in pivots:
            if z[j] != 0:
                z = [x - y * z[j] for x, y in zip(z, b, strict=True)]
        j = next((k for k, x in enumerate(z[:-n]) if x != 0), None)
        if j is None:
            relations.append(z[-n:])
        else:
            t = F(1) / z[j]
            pivots.append((j, [x * t for x in z]))
    return pivots, relations


def verify(i, j):
    F, U, V, A, B, S, k = inputs(i, j)
    _, unpack, _ = setup(i, j)

    def load(z):
        # setup and inputs can make distinct Python field types
        if j == 0:
            L = type(F().a)
            return F(L(*z[:2]), L(*z[2:]))
        return unpack(z)

    doc = read(f"basis11_{i}_{j}")
    W, P = [[[load(z) for z in r] for r in doc[name]] for name in ("basis", "pencil")]
    assert [len(r) for r in W] == [8] * 4 and [len(r) for r in P] == [10] * 2
    assert len(span(W)[0]) == 4 and len(span(P)[0]) == 2

    if j == 2:
        F, U, V, A, B, S, k = convert(F, U, V, A, B, S, k)
        W, P = [[[F(x) for x in r] for r in mat] for mat in (W, P)]

    def times(a, C):
        return [
            [sum(a[l] * C[key(l, m)][h] for l in range(4)) for h in range(8)]
            for m in range(4)
        ]

    T = times(S, U)
    G = times(A, U) + [[-z for z in r] for r in times(B, V)]
    E = [
        [sum(z * r[h] for z, r in zip(w, G, strict=True)) for h in range(8)] for w in W
    ]
    assert len(span(T + E)[0]) == 4 and len(span(T)[0]) == 4
    print("independent sections and base divisor checked", flush=True)

    # Express each y_0 y_j in the x_i x_j coordinates by comparing coefficients on D.
    piv, rels = span(U)
    assert len(piv) == 8 and len(rels) == 2

    def lift(row):
        t = row + [F(0)] * 10
        for h, b in piv:
            t = [a - c * t[h] for a, c in zip(t, b, strict=True)]
        assert all(z == 0 for z in t[:8])
        return [-z for z in t[8:]]

    Y = [lift(V[key(0, h)]) for h in range(4)]
    quartics = mons(4)

    def shift(pair, row):
        out = [F(0)] * 35
        for t, z in zip(IJ, row, strict=True):
            out[quartics.index(tuple(sorted(pair + t)))] = z
        return out

    ideal = [shift(t, r) for r in rels for t in IJ]
    assert len(span(ideal)[0]) == 19
    mixed = [shift((0, h), Y[l]) for h, l in product(range(4), repeat=2)]
    for p in P:
        H = [
            [
                sum(z * W[a][h] * W[b][l] for z, (a, b) in zip(p, IJ, strict=True))
                for l in range(8)
            ]
            for h in range(8)
        ]
        for m in range(8):
            assert (
                sum(
                    H[h][l] * U[key(h, l)][m] + H[h + 4][l + 4] * V[key(h, l)][m]
                    for h, l in product(range(4), repeat=2)
                )
                == 0
            )
        coeff = [H[h][l + 4] + H[l + 4][h] for h, l in product(range(4), repeat=2)]
        odd = [
            sum(z * r[m] for z, r in zip(coeff, mixed, strict=True)) for m in range(35)
        ]
        assert len(span(ideal + [odd])[0]) == 19
    print("even and mixed terms vanish in both quadrics", flush=True)


if __name__ == "__main__":
    verify(*arguments())
