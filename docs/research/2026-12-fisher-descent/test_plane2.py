"""Mutation tests and a separate modular check from the original short matrix."""

from copy import deepcopy
from itertools import combinations_with_replacement, product
from fractions import Fraction as F
from check_plane2 import check
from check_reduce2 import inputs, verify, read


def split(p, r, u, v, doc, change, plane):
    # Scalar extension to four residue embeddings. No tower arithmetic.
    def reduce(t):
        a = F(t)
        return a.numerator * pow(a.denominator, -1, p) % p

    def dot(x, y):
        return sum(a * b for a, b in zip(x, y, strict=True)) % p

    def field(row, signs):
        return dot(map(reduce, row), signs)

    def quad(arr):
        idx = list(combinations_with_replacement(range(4), 2))
        return [
            [arr[idx.index(tuple(sorted([i, j])))] for j in range(4)] for i in range(4)
        ]

    def gram(X, A):
        return [
            [
                sum(a * b * A[i][j] for i, a in enumerate(x) for j, b in enumerate(y))
                % p
                for x in X
            ]
            for y in X
        ]

    def at(e, h):
        L = [1, r, e, e * r]
        M = L + [h * x for x in L]
        E = [
            1,
            r,
            e * field(["542428886303031/32128", "-1527870349/64256"], [1, r]),
            e * field(["2571190162002047/64256", "375772689/8032"], [1, r]),
        ]
        X = [
            [
                field(row[i : i + 4], E) * pow(int(doc["modulus"]), -1, p) % p
                for i in range(0, 16, 4)
            ]
            for row in change
        ]
        A = quad([field(row, M) for row in read("short_comp_12")["quad"]])
        B = gram(X, A)
        assert B == quad([field(row, M) for row in doc["quad"]])
        S = [
            [field([z for pair in x for t in pair for z in t], M) for x in row]
            for row in plane
        ]
        return gram(S, B)

    images = [at(e, h) for e, h in product((u, -u), (v, -v))]
    for i, j in combinations_with_replacement(range(5), 2):
        a, b, c, d = [x[i][j] for x in images]
        assert (a - b + c - d) % p == 0
    return True


def run():
    doc, change = inputs()
    plane = read("plane2_12")
    _, B = verify(doc, change)
    check(B, plane)
    for tag in range(5):
        a, x, y = map(deepcopy, (doc, change, plane))
        if tag == 0:
            x[0][1] = str(F(x[0][1]) + 1)
        if tag == 1:
            x[0] = x[1]
        if tag == 2:
            a["quad"][3][7] = str(F(a["quad"][3][7]) + 1)
        if tag == 3:
            y[0] = y[2]
        if tag == 4:
            y[1][1][0][1][0] = str(1 + F(y[1][1][0][1][0]))
        try:
            check(verify(a, x)[1] if tag < 3 else B, y)
        except AssertionError:
            continue
        raise AssertionError("mutation accepted")
    print("five mutations rejected")
    total = 0
    for p, r, u, v in [
        (107, 75, 28, 39),
        (151, 142, 7, 52),
        (173, 111, 45, 81),
        (179, 14, 50, 2),
        (211, 28, 6, 28),
    ]:
        assert r * r % p == 828680528299 % p
        for z, k in [(u, "q"), (v, "delta")]:
            a, b = map(F, read("theta7_12")[k])
            assert (z * z - a - b * r).numerator % p == 0 and (
                z * z - a - b * r
            ).denominator % p
        try:
            split(p, r, u, v, doc, change, plane)
        except ValueError as ex:
            if "invertible" in str(ex):
                continue
            raise
        total += 1
        print(p, "four specializations passed")
    assert total >= 2


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    run()
