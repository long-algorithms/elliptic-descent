"""Independent specializations of product matrices, quadratic pencils and maps."""

from itertools import product
from sympy import primerange, sqrt_mod
from flint import nmod_mat as Mat
from reduction_group import finite, chart
from quartic11 import inputs, flatten, IJ, read, Q, arguments


def dot(a, b):
    return sum(x * y for x, y in zip(a, b, strict=True))


def mon(x):
    return [x[i] * x[j] for i, j in IJ]


def maps(q, p):
    # Recover the target coordinates from a column of quadratic monomials.
    C = Mat(q, p)
    h = C.ncols()
    assert C.rank() == h
    G = C.transpose().rref()[0].tolist()
    piv = [next(i for i, t in enumerate(row) if t) for row in G]
    H = Mat([q[i] for i in piv], p).inv().tolist()

    def apply(b):
        b0 = [b[i] for i in piv]
        v = [int(dot(z, b0)) % p for z in H]
        assert all((dot(row, v) - y) % p == 0 for row, y in zip(q, b, strict=True))
        return v

    return apply


def bases(i, j, p):
    def red(x):
        return int(x.numerator) * pow(int(x.denominator), -1, p) % p

    if j == 0:
        d = read(f"dlfour{i}_1")
        for t in sqrt_mod(d["D"], p, all_roots=True):
            y = dot([1, t], [red(Q(*z)) for z in d["d"]]) % p
            for e in sqrt_mod(y, p, all_roots=True):
                if t * e % p:
                    yield [1, t, e, t * e]
    else:
        theta = read(f"theta7_{i}")
        for r in sqrt_mod(
            {12: 828680528299, 16: 288950584484881}[i], p, all_roots=True
        ):
            q, d = [
                dot([1, r], [red(Q(z)) for z in theta[k]]) % p for k in ["q", "delta"]
            ]
            for u, e in product(
                sqrt_mod(q, p, all_roots=True), sqrt_mod(d, p, all_roots=True)
            ):
                if r * u * e % p:
                    yield [1, r, u, r * u, e, r * e, u * e, r * u * e]


def audit(i, j, doc, count=3):
    M, U, V, A, B, S, k = inputs(i, j)
    E = read(f"lfour{i}_1")[0]
    hits = 0
    for p in primerange(31, 1500):
        if p in E["S"]:
            continue
        try:
            base = next(bases(i, j, p))

            def red(q):
                return int(q.numerator) * pow(int(q.denominator), -1, p) % p

            def m(z):
                return dot([red(Q(t)) for t in z], base) % p

            def vector(r):
                return [m(flatten(z)) for z in r]

            def rows(s):
                return [[m(z) for z in r] for r in doc[s]]

            sections, cols, forms = map(rows, ["sections", "products", "pencil"])
            P, R = [list(map(vector, r)) for r in (U, V)]
            a, b = vector(A), vector(B)
        except (ValueError, StopIteration):
            continue
        if Mat(cols, p).rank() != 8:
            continue
        assert Mat(forms, p).rank() == 2 and (Mat(forms, p) * Mat(cols, p)).rank() == 0
        recover = maps(cols, p)
        lower = maps(P + R, p)
        size = (
            1
            + p
            + sum(
                (pow(x * (x * x + E["A"] * x + E["B"]), (p - 1) // 2, p) + 1) % p - 1
                for x in range(p)
            )
        )
        seen = set()
        for pt in finite(forms, p):
            chart(forms, p, pt)
            z = recover(mon(pt))
            w = lower(mon(z[:4]) + mon(z[4:]))
            assert any(w) and any(z[:4]) and any(z[4:])
            l = [dot(row[:8], z) % p for row in sections]
            f = dot(a + b, z) % p
            assert all(
                (u - f * v) % p == 0 for u, v in zip(mon(l), mon(pt), strict=True)
            )
            seen.add(pt)
        assert len(seen) == size
        print("finite model", i, j, p, len(seen), flush=True)
        hits += 1
        if hits == count:
            return
    raise ValueError("too few specializations")


if __name__ == "__main__":
    i, j = arguments()
    audit(i, j, read(f"quartic11_{i}_{j}"))
