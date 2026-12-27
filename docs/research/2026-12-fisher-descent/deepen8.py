"""Continue the low-prime branches. The standard files remain unchanged."""

import functools
import json
import operator
import sys
from pathlib import Path

from check8 import certify
from lift_adic8 import make_point
from load_cover import load


def deepen(i, src=Path("."), cache=None, depths=None):
    if depths is None:
        depths = {2: 1280, 3: 800}
    _e, o, T, K, U, J, d, s, classes, pts, _ = load(i, src, cache)
    for p, N in depths.items():
        z = make_point(o, T, K, U, J, d, s, classes, p, pts[str(p)], N)
        stats = certify(p, z, pts[str(p)], o, T, K, U, J, d, s, classes)
        branches = functools.reduce(operator.iadd, stats["classes"].values(), [])
        depth = min(stats["base"] + [c[k] for c in branches for k in ["R", "z"]])
        slack = min(stats["slack"] + [q for c in branches for q in c["slack"]])
        print(i, p, "depth", depth, "slack", slack, flush=True)
        assert min(depth, slack) >= N - 130
        out = {"row": i, "p": p, "N": N, "point": z, "margins": stats}
        Path(f"deep8_{i}_{p}.json").write_text(
            json.dumps(out, separators=(",", ":")) + "\n"
        )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    for i in map(int, sys.argv[1:]):
        deepen(i, cache=Path(f"cache_{i}.json"))
