"""Regression, cross-implementation and rejection tests for the nine-row audit."""

from pathlib import Path
import json
from copy import deepcopy
from fractions import Fraction
from cypari import pari
import check_five as five
import check_four as four
import check_local as local
from projections import ALPHA, ETA
from pushout import cons, value
from audit import ij4

EXPECTED = {
    3: ([3, 709], 2, 739059),
    12: ([3, 73], 2, 41610),
    13: ([5, 11, 19, 37], 8, -518),
    15: ([7, 29, 31], 0, None),
    16: ([2, 442271], 2, 1122),
    22: ([3, 5, 36979], 0, None),
}


def rejects(check, *args):
    try:
        check(*args)
    except (AssertionError, ValueError, ArithmeticError):
        return
    raise AssertionError("mutated input was accepted")


def mutations(o, pts, ev, od):
    for name in ("cross", "L", "Z"):
        altered = deepcopy(o)
        altered[name][0][0][0] += 1
        rejects(five.reconstruct, altered)
    for p in (2, 23):
        v = deepcopy(pts[str(p)])
        v[1][0] += v[1][1]
        rejects(local.finite, o, v, ev, od, p)
    real = pts["0"].copy()
    real[1] = real[2]
    rejects(local.real, o, real, ev, od)
    print("Rejected all six mutations")


def run():
    assert ETA == local.ETA
    four.audit(Path("lfour5_1.json"))
    for i, (negative, count, first) in EXPECTED.items():
        p = Path(f"dlfour{i}_1.json")
        data = json.loads(Path(p.name[1:]).read_text())[0]
        assert data["i"] == i and data["alpha"] == ALPHA[i]
        vals, neg, scales = local.audit(p)
        assert neg == negative and len(scales) == count
        assert min(scales, key=abs, default=None) == first
        o = json.loads(p.read_text())
        pts = json.loads(Path(f"c5_{i}.json").read_text())
        # Check the determinantal-divisor normalization by the alternative
        # unimodular row operations of the earlier Fisher certificate.
        ev, od, c = five.reconstruct(o)
        x, y, z = cons(o)
        assert c == z and ev == [a / z for a in x] and od == [a / z for a in y]
        for q in vals:
            if not q:
                continue
            X, w = pts[str(q)]
            g = value(X, x, ij4) + Fraction(*w) * value(X, y, four.indices[3])
            b = (g / z).numerator * (g / z).denominator
            assert four.label(b, q) == four.label(vals[q], q)
            assert (pari.hilbert(b, ETA[i], q) < 0) == (q in neg)
        if i == 3:
            mutations(o, pts, ev, od)
    print("All covering and sign regressions passed.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    run()
