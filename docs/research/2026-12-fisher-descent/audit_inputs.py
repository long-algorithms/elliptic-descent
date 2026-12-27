"""Verify all eighth-stage witnesses against a fresh reconstruction."""

import json
import sys
from pathlib import Path

from check8 import certify
from check8 import verify as adic
from check_real8 import verify as arch
from load_cover import load


def audit(i, src=Path("."), path=Path(".")):
    decoded = load(i, src)
    _e, o, T, K, U, J, d, s, classes, pts, _ = decoded
    stats = adic(i, src, path, decoded=decoded)
    arch(i, src, path, decoded=decoded)
    for p in (2, 3):
        deep = path / f"deep8_{i}_{p}.json"
        if not deep.exists():
            continue
        aux = json.loads(deep.read_text())
        assert aux["p"] == p and aux["row"] == i
        z = certify(p, aux["point"], pts[str(p)], o, T, K, U, J, d, s, classes)
        assert z == aux["margins"]
        bound = aux["N"] - 130
        assert bound >= 600
        assert min(z["base"] + z["slack"]) >= bound
        for group in z["classes"].values():
            assert all(min(b["R"], b["z"], *b["slack"]) >= bound for b in group)
    print(i, "all local inputs verified", len(stats) + 1, "places", flush=True)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    for i in map(int, sys.argv[1:]):
        audit(i)
