"""Verify the additional 4-coverings and the oriented Kummer classes."""

from pathlib import Path
import json
from fractions import Fraction as R
from check_four import audit, exact_root, square
from eta_lift import INPUT, multiply, norm
from math import prod


def verify(i):
    path = Path(f"eta5_{i}.json")
    e, c, m, h, f = json.loads(path.read_text())
    U, V, scales, _ = audit(path)
    d, eta, x, y, z, t = INPUT[i]
    old = json.loads(Path(f"lfour{i}_1.json").read_text())[0]
    assert e["translated"] is True and e["S"] == old["S"]
    assert e["i"] == i and e["curve"] == old["curve"] and e["alpha"] == eta
    assert len(scales) == len(U) == {12: 32, 16: 128}[i] and V == {1, d}
    A, B = e["A"], e["B"]
    s = exact_root(R(A * A - 4 * B, d))
    assert s > 0 and x * x - d * y * y == eta * z * z
    assert all(
        not square(
            prod(v for k, v in enumerate([B, old["alpha"], eta]) if mask >> k & 1)
        )
        for mask in range(1, 8)
    )
    Q, W = e["forms"][0]
    unit = (t * x, t * y)

    def mul(a, b):
        return multiply(a, b, d)

    def inv(a):
        return (R(a[0], norm(a, d)), R(-a[1], norm(a, d)))

    def scale(a, b):
        return tuple(u * b for u in a)

    def sub(a, b):
        return tuple(u - v for u, v in zip(a, b))

    # W - theta Q = unit times the square of a binary quadratic.
    C = [
        mul((R(w) + R(A * q, 2), -s * q / 2), inv(unit))
        for q, w in zip(Q, W, strict=True)
    ]
    root = exact_root((C[0][0] - exact_root(norm(C[0], d))) / 2)
    assert root
    a = (root, C[0][1] / (2 * root))
    b = scale(mul(C[1], inv(a)), R(1, 2))
    r = scale(mul(sub(C[2], mul(b, b)), inv(a)), R(1, 2))
    assert C == [
        mul(a, a),
        scale(mul(a, b), 2),
        sub(mul(b, b), scale(mul(a, r), -2)),
        scale(mul(b, r), 2),
        mul(r, r),
    ]
    print(i, "oriented eta verified, scales", m["k"], h["h"])


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    for i in (12, 16):
        verify(i)
