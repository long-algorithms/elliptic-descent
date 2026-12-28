"""A fixed member for model two using the selected conjugation over K."""

from fixed11 import resolve, Q, extend, read, pack, save, det, bits
from quartic11 import flatten
from audit11 import bases
import argparse


def residues(i, D, old, v, tau):
    # Simple linear residue places in M. Nonzero denominators and nonzero roots are required.
    if i != 16:
        return
    p = 149
    places = list(bases(i, 2, p))

    def test(eps):
        base = next(r for r in places if (r[1], r[2], r[4]) == (76, eps, 54))
        assert all(t % p for t in base)

        def red(x):
            return (
                sum(
                    int(q.numerator) * pow(int(q.denominator), -1, p) * c
                    for q, c in zip(flatten(x), base, strict=True)
                )
                % p
            )

        return [red(x) for x in (D, old, v.bar(), tau(v))]

    x, y = test(18), test(131)
    assert x == [55, 74, 110, 65] and y == [103, 48, 65, 110]
    assert pow(x[0], 74, p) == p - 1
    assert pow(x[0] * x[2], 74, p) == p - 1
    assert pow(y[0] * y[1], 74, p) == p - 1
    print("nonsquare witnesses", p, x, y, flush=True)


def fixed(i, raw=False):
    tag = "" if raw else "small_"
    stem = "quartic11" if raw else "basis11"
    F, unpack, old, M, H, J = resolve(i, 2, not raw)

    def tau(x):
        return F(x.a.bar(), x.b.bar() if i == 12 else -x.b.bar())

    a, b, c, d, e, t, r, s, D, h, v = map(unpack, read(f"{tag}fac11_{i}_2")[0])
    if not raw:
        residues(i, D, old, v, tau)
    g = (tau(v) / D).sqrt()
    assert g * g * D == tau(v) != 0
    N = extend(F, D)
    S = extend(M, M(D))

    def slow(x):
        return N(unpack(x.a.coords()), unpack(x.b.coords()))

    def fast(x):
        return S(M(x.a), M(x.b))

    B = S(M(r), M(1))
    C = S(M(s), M(h))
    disc = B * B - 4 * C
    for sign in (1, -1):
        x = S(-M(tau(h)), M(g) * sign)
        z = x * x + x * M(tau(r)) + M(tau(s))
        det0 = (z * z - (x + M(tau(h))) * (x + M(tau(h))) * M(tau(D))) * M(tau(a))
        ratio = slow(det0 / disc)
        try:
            root = ratio.sqrt()
        except AssertionError:
            continue
        assert root != 0 and fast(root) * fast(root) * disc == det0

        def conj(z):
            return M(tau(unpack(z.coords())))

        Q0 = [
            [x * conj(w) + S(conj(y)) for w, y in zip(row, col, strict=True)]
            for row, col in zip(H, J, strict=True)
        ]
        assert det(Q0) == det0
        print("determinant match", sign, bits([[g, root]]), flush=True)
        save(f"{tag}paired11_{i}_2", pack([[F(1), g * sign, root.a, root.b]]))
        return
    raise ValueError("no determinant match")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("row", type=int, choices=(12, 16))
    parser.add_argument("--raw", action="store_true")
    args = parser.parse_args()
    fixed(args.row, args.raw)
