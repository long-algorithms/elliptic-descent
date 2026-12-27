"""Recover the seventh scale with local Kummer cosets and exhibit local translations."""

from local7 import terms, adic, real7
from fractions import Fraction as Fr
from audit8 import S, issq
import json
from descent import model, assign, image, label, slist


def solvepoint(p, r, A, B):
    if issq(r, p):
        return "identity"
    if issq(r * B, p):
        return "torsion"
    for k in [0, 1, -1] + list(range(2, 70)):
        for m in range(1, 100):
            X = m * Fr(p) ** k
            if issq(r * X, p) and issq(X * (X * X + A * X + B), p):
                return str(X)
    raise ValueError(f"No small Kummer witness found at {p}")


def search(o, l, r):
    a, b, s = r["mu"]
    T = terms(o, l, r, (int(a), int(b), Fr(s)))
    A, B = model(json.load(open("fisher.json"))["curve"])
    c = json.load(open("places8.json"))
    assert real7(o, T)
    offsets = {0: 1}
    values = {}
    for p in S:
        x, w = c[str(p)]
        y = adic(x, Fr(*w), p, o, T)
        values[p] = y
        offsets[p] = label(y.numerator * y.denominator, p)
    places = [0] + S
    assert slist(A, B) == places
    groups = {p: image(A, B, p) for p in places}
    classes = assign(places, groups, offsets)
    print("Candidates from local images", len(classes))
    scale = classes[0]
    return scale, {str(p): solvepoint(p, values[p] / scale, A, B) for p in S}


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    o, l, r = [json.load(open(n)) for n in ("cover8.json", "comp7.json", "lift7.json")]
    scale, pts = search(o, l, r)
    assert (scale, pts) == (r["scale"], r["points"])
    print("Scale and local Kummer witnesses reproduced", scale)
