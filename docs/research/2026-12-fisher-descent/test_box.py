"""Exact differential and planted-solution tests for box.cpp, standard Python."""

from math import gcd, isqrt, comb
from random import Random
from subprocess import check_output


def run(cases):
    data = "".join(" ".join(map(str, [h, *f])) + "\n" for h, f in cases)
    blocks = check_output(["./box"], input=data, text=True).split(".\n")
    assert not blocks.pop() and len(blocks) == len(cases)
    return [[tuple(map(int, line.split())) for line in b.splitlines()] for b in blocks]


def brute(h, f):
    out = []
    for b in range(1, h + 1):
        for a in range(-h, h + 1):
            if gcd(a, b) != 1:
                continue
            n = sum(c * a ** (4 - i) * b**i for i, c in enumerate(f))
            if n >= 0 and isqrt(n) ** 2 == n:
                out.append((a, b, isqrt(n)))
    return out


def test():
    rng = Random(19)
    cases = [
        (rng.randrange(19, 94), [rng.randint(-32, 32) for _ in range(5)])
        for _ in range(60)
    ]
    cases.extend(
        [
            (75, [0] * 5),
            (50, [1, 0, 2, 0, 1]),
            (51, [-1, 0, 0, 0, -1]),
            (89, [0, -1, 0, 0, 1]),
        ]
    )
    for (h, f), found in zip(cases, run(cases), strict=True):
        assert found == brute(h, f)
    # Fermat for fourth powers gives an independent oracle for large boxes.
    # (m a - n b)^4 + b^4 is a square iff m a = n b for b>0.
    large = []
    truth = []
    for h, n, m in [
        (8192, -8192, 1),
        (8192, 8192, 1),
        (8193, 4095, 8192),
        (13500, -7, 13500),
        (9000, 9001, 1),
        (16385, -16384, 16385),
    ]:
        assert gcd(n, m) == 1
        f = [comb(4, i) * m ** (4 - i) * (-n) ** i for i in range(5)]
        f[-1] += 1
        large.append((h, f))
        truth.append([(n, m, m * m)] if max(abs(n), m) <= h else [])
    assert run(large) == truth
    print("passed", len(cases), "direct comparisons and", len(large), "boundary tests")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    test()
