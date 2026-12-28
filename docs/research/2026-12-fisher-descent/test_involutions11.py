"""Falsify pencil conjugations at degree-one places of the model-two coefficient field."""

from audit11 import bases
from fixed11 import read, Q, key, setup
from quartic11 import flatten
from flint import nmod, nmod_mat
from sympy import primerange
import sys


def check(i, stem="quartic11"):
    old = flatten(setup(i, 2)[2])
    H, J = [[list(map(Q, v)) for v in row] for row in read(f"{stem}_{i}_2")["pencil"]]
    E = read(f"lfour{i}_1")[0]
    A, B = E["A"], E["B"]
    c4, c6 = 16 * (A * A - 3 * B), -64 * A**3 + 288 * A * B

    def calc(p, base):
        def red(v):
            return nmod(
                int(
                    sum(
                        t.numerator * w * pow(int(t.denominator % p), -1, p)
                        for t, w in zip(v, base, strict=True)
                    )
                    % p
                ),
                p,
            )

        def matrix(row):
            a = list(map(red, row))
            return [[a[key(j, k)] / (1 + (j != k)) for j in range(4)] for k in range(4)]

        h, j = map(matrix, (H, J))

        def val(x):
            return nmod_mat(
                [[t * x + y for t, y in zip(r, s)] for r, s in zip(h, j)], p
            ).det()

        a = nmod_mat(h, p).det()
        if not a:
            raise ValueError
        e = val(0) / a
        z = [val(x) / a - x**4 - e for x in (1, -1, 2)]
        c = (z[0] + z[1]) / 2
        b = (z[2] - 4 * c - z[0] + z[1]) / 6
        d = (z[0] - z[1]) / 2 - b
        I = 12 * e - 3 * b * d + c * c
        L = 72 * c * e + 9 * b * c * d - 27 * d * d - 27 * b * b * e - 2 * c * c * c
        if not I or not c6 % p:
            raise ValueError
        t = L * c4 / (2 * c6 * I)
        if not t:
            raise ValueError
        assert t * t * c4 == I and 2 * c6 * t * t * t == L
        r, s = b / 2, (c - 4 * A * t) / 6
        D = r * r + 2 * s - c
        if not D:
            raise ValueError
        h = (r * s - d / 2) / D
        assert s * s - D * h * h == e
        v = h * h - r * h + s
        return red(old), D, v

    count = 0
    first = {}
    for p in primerange(31, 1500):
        if p in E["S"]:
            continue
        try:
            rows = {(w[1], w[2], w[4]): calc(p, w) for w in bases(i, 2, p)}
        except (ValueError, ZeroDivisionError):
            continue
        for (r, u, e), (old0, D, v) in rows.items():
            v0, v1, v2 = [
                rows[r, a % p, b % p][2] for a, b in [(u, -e), (-u, e), (-u, -e)]
            ]
            if not all([old0, D, v, v0, v1, v2]):
                continue
            count += 1
            for label, c in zip(
                ["old", "id", "e", "epsilon", "both"], [old0, v, v0, v1, v2]
            ):
                if label not in first and (D * c) ** ((p - 1) // 2) == -1:
                    first[label] = [p, r, u, e, int(D), int(c)]
        if count >= 48:
            break
    expected = {"old", "id", "e", "both" if i == 12 else "epsilon"}
    assert count >= 48 and set(first) == expected
    print(i, count, first, flush=True)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    check(int(sys.argv[1]))
