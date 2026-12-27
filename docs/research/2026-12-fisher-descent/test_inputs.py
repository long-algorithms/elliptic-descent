"""Negative controls on actual signed local coordinates. Run without optimization."""

import json
import sys
from copy import deepcopy
from pathlib import Path

from check8 import certify
from load_cover import load


def reject(i, src=Path("."), path=Path("."), cache=None):
    _, o, T, K, U, J, d, s, classes, pts, _ = load(i, src, cache)
    data = json.loads((path / f"adic8_{i}.json").read_text())

    def check(p, q):
        return certify(p, q, pts[str(p)], o, T, K, U, J, d, s, classes)

    total = 0
    for p in (2, 3):
        a = data["finite"][str(p)]
        check(p, a)
        key = str(classes[0])
        table = []
        for h in ("X", "w", "v"):
            bad = deepcopy(a)
            bad[h][0] += 1
            table.append(bad)
        for m in ("R", "z", "sign", "omit"):
            bad = deepcopy(a)
            b = bad["branches"][key][0]
            if m == "R":
                b["R"][0] += 1
            elif m == "z":
                b["z"][0][0] += 1
                b["z"][1][0] -= 1
            elif m == "sign":
                b["z"][1] = b["z"][0]
            else:
                bad["branches"][key].pop()
            table.append(bad)
        for bad in table:
            try:
                check(p, bad)
            except AssertionError:
                total += 1
            else:
                raise AssertionError(("corruption accepted", i, p))
    print(i, "rejected corruptions", total, flush=True)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    for i in map(int, sys.argv[1:]):
        reject(i)
