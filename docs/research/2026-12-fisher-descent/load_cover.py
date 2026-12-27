"""Load the arithmetic of a certified ninth-stage input through the prior checker."""

import json
from pathlib import Path

from check_last import SIXTH, companion, discriminant, get, read, verify


def load(i, path=Path("."), cache=None):
    e, o, l, r, T = get(i, path, verify=cache is None or not cache.exists())
    k = discriminant(e)
    data = read(path / f"theta7_{i}.json")
    scale = r["scale"]
    assert scale == data["scale"]
    obj = companion(o, l, k, SIXTH[i])
    if cache is not None and cache.exists():
        b = read(cache)
    else:
        obj.check(data)
        b = obj.rebuild(data)
        if cache is not None:
            cache.write_text(json.dumps(b))
    U, J, d = verify(o, T, b, k, e["S"][1:], scale, obj, data)
    classes = read(path / f"eighth_{i}.json")["options"]
    direct = read(path / f"direct7_{i}.json")
    inf = read(path / f"real7_{i}.json")
    if i == 12:
        direct["43"][2][0] *= -1
    return e, o, T, k, U, J, d, scale, classes, direct, inf


if __name__ == "__main__":
    import sys

    for i in map(int, sys.argv[1:]):
        e, o, T, k, U, J, d, scale, classes, direct, inf = load(
            i, cache=Path(f"cache_{i}.json")
        )
        print(i, k, d, scale, classes, inf, flush=True)
