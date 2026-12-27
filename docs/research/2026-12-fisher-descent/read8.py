"""Read all signed branches after running audit_inputs.py.

Finite inputs are exact rational approximations with a common guaranteed
absolute precision. A real input is a tuple of rational brackets.
"""

import json
from fractions import Fraction as Q
from pathlib import Path
from typing import NamedTuple


class Point(NamedTuple):
    X: tuple
    w: object
    v: object
    R: object
    z: object
    precision: int | None


def finite_points(i, p, t, path=Path("."), deep=True):
    """Yield all points at the indicated finite prime and eighth class."""
    aux = path / f"deep8_{i}_{p}.json"
    if deep and aux.exists():
        data = json.loads(aux.read_text())
        pt, m = data["point"], data["margins"]
    else:
        pt = json.loads((path / f"adic8_{i}.json").read_text())["finite"][str(p)]
        m = json.loads((path / f"margins8_{i}.json").read_text())[str(p)]
    X, w, v = tuple(pt["X"]), Q(*pt["w"]), Q(*pt["v"])
    for b, c in zip(pt["branches"][str(t)], m["classes"][str(t)], strict=True):
        for z in b["z"]:
            yield Point(X, w, v, Q(*b["R"]), Q(*z), min(*m["base"], c["R"], c["z"]))


def real_points(i, t, path=Path(".")):
    """Yield high precision rational enclosures for all real branches."""

    def iv(box):
        lo, hi = box
        return Q(*lo), Q(*hi)

    data = json.loads((path / f"real8_{i}.json").read_text())
    X = tuple(map(iv, data["X"]))
    w, v = iv(data["w"]), iv(data["v"])
    for b in data["branches"][str(t)]:
        for z in b["z"]:
            yield Point(X, w, v, iv(b["R"]), iv(z), None)


if __name__ == "__main__":
    for i in [12, 16]:
        table = json.loads(Path(f"adic8_{i}.json").read_text())
        for t in table["classes"]:
            finite = [q for p in table["finite"] for q in finite_points(i, int(p), t)]
            reals = list(real_points(i, t))
            print(
                i,
                t,
                "finite",
                len(finite),
                "minimum digits",
                min(a.precision for a in finite),
                "real",
                len(reals),
            )
