"""Small positive examples and deliberately corrupted certificates."""

import json
from copy import deepcopy
from itertools import product

import audit
import audit8
from descent import P, curved
from search import leaves, roots, search_box


def tests():
    assert roots(0, 0, 0) is None
    assert roots(0, 0, 7) == []
    assert roots(0, 2, 1) == []
    assert set(roots(-2, 1, 3)) == {-1}
    # The embedded curve xz=y^2, w^2=yz-2x^2 has (1,3,9,5).
    pset = [3, 5, 7, 13, 23, 31, 163]
    A = curved([0, 0, 1, 0, -1, 0, 0, 0, 0, 0])
    B = curved([2, 0, 0, 0, 0, -1, 0, 0, 0, 1])
    for p in pset:
        # Produce bad reduction while keeping a primitive, visible rational point.
        U = P.matdiagonal([p, 1, p, 1])
        f, g = [U.mattranspose() * q * U for q in (A, B)]
        w = P([1, 3 * p, 9, 5 * p]).Col()
        assert all((w.mattranspose() * q * w)[0] == 0 for q in (f, g))
        assert any((V**-1 * w).denominator() == 1 for V in leaves(f, g, p))
    points = set(tuple(x) for x in search_box(P.matid(4), A, B, [10] * 4))
    target = set()
    for x, y, z, w in product(range(-10, 11), repeat=4):
        if x * z == y * y and w * w == y * z - 2 * x * x and (x or y or z or w):
            target.add((x, y, z, w))
    assert points == target and (1, 3, 9, 5) in points
    print("Planted points and brute-force comparison passed")


def reject(fn, *args):
    try:
        fn(*args)
    except (AssertionError, ArithmeticError):
        return
    raise RuntimeError("corruption accepted")


def negative():
    data = json.load(open("covers4.json"))
    C = data[0]
    row = next(t for t in C["candidates"] if t["lifts"])
    Z = deepcopy(row["lifts"][0])
    W = json.load(open("local.json"))[0]
    Z["map"][0][0] += 1
    reject(audit.testlift, Z, row, C, W, json.load(open("fisher.json")))
    Z = row["lifts"][0]
    W["23"] = [0] * 4
    reject(audit.loc, Z["F"], Z["G"], W)
    o = json.load(open("cover8.json"))
    o["L"][0][0][0] += 1
    reject(audit8.tangent, o)
    o = json.load(open("cover8.json"))
    o["cross"][0][0][0] += 1
    reject(audit8.cons, o)
    o = json.load(open("cover8.json"))
    C = json.load(open("places8.json"))
    a, b, c = audit8.cons(o)
    reject(audit8.hensel, o, C, [x / c for x in a], [x / c for x in b], 10231)
    print("Five corrupted witnesses rejected")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions are required")
    tests()
    negative()
