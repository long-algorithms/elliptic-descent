"""Check the model-two pencil via polynomial interpolation and a determinant in the tower."""

from fixed11 import setup, read, key, compact, extend, Q
import argparse


def verify(i, raw=False):
    tag = "" if raw else "small_"
    stem = "quartic11" if raw else "basis11"
    F, u, _ = setup(i, 2)
    C = compact(F, F(0))

    def conjugate(x):
        return F(x.a.bar(), x.b.bar() if i == 12 else -x.b.bar())

    a, _, _, _, _, _, r, s, D, h, v = map(u, read(f"{tag}fac11_{i}_2")[0])
    one, g, R, S = map(u, read(f"{tag}paired11_{i}_2")[0])
    assert one == 1 and D != 0 and v == h * h - r * h + s
    assert C(g) * C(g) * C(D) == C(conjugate(v)) != 0
    X, Y = [[u(z) for z in row] for row in read(f"{stem}_{i}_2")["pencil"]]

    def determinant(row):
        # Pair the first two rows with the complementary last two columns.
        def minor(i, j, l):
            return (
                row[key(i, l)] * row[key(i + 1, j)]
                - row[key(i, j)] * row[key(i + 1, l)]
            )

        total = 0
        for j in range(4):
            for l in range(j + 1, 4):
                t, w = [x for x in range(4) if x not in (j, l)]
                total += (-1) ** (j + l + 1) * minor(0, j, l) * minor(2, t, w)
        return total

    def halves(Z):
        return [x if i in (0, 4, 7, 9) else x * Q(1, 2) for i, x in enumerate(Z)]

    H, J = halves(X), halves(Y)
    for x in range(-2, 3):
        left = determinant([p * x + q for p, q in zip(H, J)])
        w = C(r) * x + C(s) + x * x
        y = C(h) + x
        assert C(left) == C(a) * (w * w - C(D) * y * y)
    N = extend(C, C(D))
    lam = N(-C(conjugate(h)), C(g))
    B = N(C(r), C(1))
    disc = B * B - 4 * N(C(s), C(h))
    root = N(C(R), C(S))
    value = determinant(
        [lam * C(conjugate(p)) + N(C(conjugate(q))) for p, q in zip(H, J)]
    )
    assert value == root * root * disc != 0
    print("five pencil evaluations and paired determinant verified", i)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("row", type=int, choices=(12, 16))
    parser.add_argument("--raw", action="store_true")
    args = parser.parse_args()
    verify(args.row, args.raw)
