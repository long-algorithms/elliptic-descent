"""Reject corrupted models and local evidence, with the originals left in place."""

from copy import deepcopy
import json
from pathlib import Path
from check_eta6 import verify_six


def negative_controls(i):
    src = json.loads(Path(f"eta6_{i}.json").read_text())
    verify_six(i, src)
    for name in ("norm", "witness", "class", "direct", "sign"):
        data = deepcopy(src)
        if name == "norm":
            data["model"]["cross"][0][0][0] += 1
        elif name == "witness":
            data["points"]["2"][0] = [0, 0, 0, 0]
        elif name == "class":
            data["scales"][0] *= -1
        elif name == "direct":
            p = next(k for k, v in data["direct"].items() if v[0] is not None)
            data["direct"][p][0][0] = [0, 0, 0, 0]
        else:
            p = next(k for k, v in data["direct"].items() if v[1][0] != v[1][1])
            data["direct"][p][1][0] ^= 1
        try:
            verify_six(i, data)
        except AssertionError:
            continue
        raise AssertionError((i, name))
    print(i, "five corruptions rejected")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    for i in (12, 16):
        negative_controls(i)
