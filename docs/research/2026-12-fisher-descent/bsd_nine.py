"""Exact arithmetic inputs and conditional strong BSD alternatives.

This does not evaluate the central L-values. The normalizing period is
the full real Neron period on the minimal curve.
"""

import json
from math import isqrt, prod
from pathlib import Path

from cypari import pari

from quadratic_descent import factors, model, sf


def run():
    curves = json.loads(Path(__file__).with_name("curves10.json").read_text())
    for i in (3, 5, 13, 6, 12, 15, 16, 19, 22):
        c, f, _ = curves[i - 1]
        a, b = model([1, 0, 0, c, f])
        d = sf(a * a - 4 * b)
        A, B = a * d, b * d * d
        F = pari.ellinit([0, A, 0, B, 0])
        assert F.elltors()[0] == 2
        N, _, tau, *_ = F.ellglobalred()
        assert tau == prod(int(F.elllocalred(p)[3]) for p in factors(int(N)))
        w = int(F.ellrootno())
        assert w == (-1 if i in (6, 19) else 1)
        if w == -1:
            print(i, "odd sign, BSD rank 1", flush=True)
            continue
        excluded = i in (3, 5, 13, 15, 22)
        # Use the rank-zero orders of Sha[16] proved in FOUR.md.
        order = {3: 64, 13: 1024, 12: 256, 16: 256}.get(i, 16)
        assert isqrt(order) ** 2 == order
        unit = int(tau) * order // 4
        assert 4 * unit == int(tau) * order
        print(
            i,
            "N",
            N,
            "Tamagawa product",
            tau,
            "rank-zero L/Omega unit",
            unit,
            "BSD ranks",
            "0" if excluded else "0 or 2",
            flush=True,
        )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    run()
