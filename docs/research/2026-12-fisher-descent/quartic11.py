"""Halve one hyperplane by products in a pair of conjugate systems."""

from quartic9 import quadratic, IJ, Q
from third_pencil import extend
from pencil9 import read
import json, argparse
from pathlib import Path
from time import monotonic


def arguments():
    if not __debug__:
        raise RuntimeError("enable assertions")
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("row", type=int, choices=(12, 16))
    ap.add_argument("model", type=int, choices=(0, 2))
    args = ap.parse_args()
    return args.row, args.model


def save(stem, doc):
    path = Path(stem + ".json")
    raw = json.dumps(doc)
    if path.exists() and path.read_text() != raw:
        raise ValueError("conflicting output " + stem)
    path.write_text(raw)


def inputs(i, j):
    if j == 0:
        from pencil9 import test

        doc = read(f"dlfour{i}_1")
        L = quadratic(doc["D"])
        d = L(*[Q(*r) for r in doc["d"]])
        M = extend(L, d)

        def unpack(z):
            return M(L(*z[:2]), L(*z[2:]))

        cols = [[L(*v) for v in row] for row in read(f"pair9_{i}_0")[0]]

        def star(x):
            return L(x.a, -x.b)

        if i == 12:
            rows, k = test(12, 0, tangent=True)
            A, B, S = [list(map(unpack, row)) for row in rows]
            k = unpack(k)
        else:
            from check_norm16 import normalized

            _, _, lin, ell, z = normalized()

            def convert(t):
                return M(L(t.a.a, t.a.b), L(t.b.a, t.b.b))

            A, B, S = [list(map(convert, row)) for row in [ell, lin, z]]
            k = M(*[L(*v) for v in read("pencil9_16")["0"]["factor"][2]])
    else:
        assert j == 2
        if i == 12:
            from half2_12 import normalize
            from check_transfer12 import products
            from check_reduce2 import unpack, M

            file = "rank_two12"
        else:
            from half2_16 import normalize
            from check_comp_transfer16 import products
            from reduce_comp16 import unpack, M

            file = "transfer_comp16"
        A, B, t = normalize()
        R = list(map(unpack, read(file)))
        S = [A[0] * v - t * t * r for v, r in zip(A, R[:4])]
        k = M(1) / S[0]
        cols = products()

        def star(x):
            return x.bar()

    return (
        M,
        [[M(x) for x in r] for r in cols],
        [[M(star(x)) for x in r] for r in cols],
        A,
        B,
        S,
        k,
    )


def lin(v, cols):
    return [
        sum(
            (x * y for x, y in zip(v, row, strict=True) if x != 0 and y != 0),
            type(v[0])(0),
        )
        for row in zip(*cols, strict=True)
    ]


def mul(a, b, cols):
    return lin([a[i] * b[j] + (a[j] * b[i] if i != j else 0) for i, j in IJ], cols)


def join(a, b, s=1):
    return [x + y * s for x, y in zip(a, b, strict=True)]


def smul(a, t):
    return [x * t for x in a]


def elimination(cols):
    """Find kernel vectors in the domain, and return a solver on the image."""
    M = type(cols[0][0])
    n = len(cols)
    basis = []
    kernel = []
    for j, v in enumerate(cols):
        q = [M(int(i == j)) for i in range(n)]
        for h, a, b in basis:
            if v[h] != 0:
                q = join(q, b, -v[h])
                v = join(v, a, -v[h])
        h = next((i for i, x in enumerate(v) if x != 0), None)
        if h is None:
            kernel.append(q)
        else:
            z = M(1) / v[h]
            basis.append((h, smul(v, z), smul(q, z)))

    def solve(v):
        q = [M(0)] * n
        for h, a, b in basis:
            if v[h] != 0:
                q = join(q, b, v[h])
                v = join(v, a, -v[h])
        assert all(x == 0 for x in v)
        return q

    return kernel, solve


def flatten(x):
    if hasattr(x, "coords"):
        return x.coords()
    if isinstance(x, Q):
        return [x]
    return flatten(x.a) + flatten(x.b)


def bits(a):
    return max(
        max(t.numerator.bit_length(), t.denominator.bit_length())
        for row in a
        for z in row
        for t in flatten(z)
    )


def pack(rows):
    return [[[str(t) for t in flatten(x)] for x in r] for r in rows]


def compute(i, j):
    t = monotonic()
    from compact11 import convert

    M, U, V, A, B, S, k = convert(*inputs(i, j))
    print("input", i, j, bits([A, B, S]), monotonic() - t, flush=True)
    assert k != 0 and mul(A, A, U) == join(mul(B, B, V), mul(S, S, U), k)
    I = [[M(int(i == j)) for i in range(4)] for j in range(4)]
    au, bu, su = [
        [mul(row, x, table) for x in I] for row, table in [(A, U), (B, V), (S, U)]
    ]
    # A a - B b = S c. The solutions give the half-hyperplane system.
    ker, _ = elimination(au + [smul(x, -1) for x in bu + su])
    assert len(ker) == 4
    print("sections", bits(ker), monotonic() - t, flush=True)
    ia, sa = elimination(au)
    ib, sb = elimination(bu)
    assert not ia and not ib
    cols = []
    ik = M(1) / k
    for d, e in IJ:
        X, Y = ker[d], ker[e]
        a, b, c = X[:4], X[4:8], X[8:]
        r, s, u = Y[:4], Y[4:8], Y[8:]
        w = smul(mul(c, u, U), ik)
        ac, bd = mul(a, r, U), mul(b, s, V)
        # (a+b)(r+s)/(A+B) = X+Y via A X=bs+cu/k and B Y=ar-cu/k.
        z = sa(join(bd, w)) + sb(join(ac, w, -1))
        cols.append(z)
    print("products", bits(cols), monotonic() - t, flush=True)
    pencil, _ = elimination(cols)
    assert len(pencil) == 2
    print("equations", bits(pencil), monotonic() - t, flush=True)
    return dict(sections=pack(ker), products=pack(cols), pencil=pack(pencil))


if __name__ == "__main__":
    i, j = arguments()
    save(f"quartic11_{i}_{j}", compute(i, j))
