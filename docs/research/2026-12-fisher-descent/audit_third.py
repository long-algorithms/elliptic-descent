"""Direct product checks for the generated companion data without a norm resultant."""

from third_pencil import setup, read, det
from math import lcm


def check(i):
    K, L, M, H, J, D, d, q = setup(i)

    def lv(row):
        return L(*[K(*v) for v in row])

    obj = read(f"fixed2_{i}")
    y, g = map(lv, obj["fixed"])
    B, C, E, z = [M(*map(lv, row)) for row in obj["factor"]]
    assert E == B * B - 4 * C and z != 0 and E != 0
    assert B.b != 0 and g != 0 and y == -(C.b / B.b).bar()
    assert D * g * g == y * y + C.a.bar() + y * B.a.bar()
    top = det(H)
    assert top != 0
    for x in (-2, -1, 0, 1, 2):
        A = [[a * x + b for a, b in zip(r, s)] for r, s in zip(H, J)]
        assert det(A) == top * (B * x + C + x * x).norm()
    print(i, "five determinant values and parameter passed", flush=True)
    t = M(y, g)
    A = [[t * M(a.bar()) + M(b.bar()) for a, b in zip(r, s)] for r, s in zip(H, J)]
    m = lcm(
        *(
            int(v.denominator)
            for row in A
            for x in row
            for h in (x.a, x.b)
            for c in (h.a, h.b)
            for v in (c.a, c.b)
        )
    )
    assert det([[a * m for a in row] for row in A]) == E * z * z * (m**4)
    print(i, "direct determinant passed", flush=True)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    import sys

    for i in (map(int, sys.argv[1:]) if sys.argv[1:] else [12, 16]):
        check(i)
