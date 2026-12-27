"""Reject deliberately corrupted data using the published checks."""

from copy import deepcopy
from fractions import Fraction

from check_quartic import verify as quartic
from check_seven import SIXTH, get, read
from last_char import certify, discriminant, extra_primes
from last_geometry import companion


def rejects(f, *a):
    try:
        f(*a)
    except AssertionError:
        return
    raise AssertionError(f"Accepted a corrupted certificate in {f.__name__}")


def corruptions(i):
    e, o, l, _r, T = get(i, verify=False)
    K = discriminant(e)
    data = read(f"theta7_{i}.json")
    obj = companion(o, l, K, SIXTH[i])
    point = read(f"quartic_{i}.json")
    quartic(i, o, point)
    point[0][0][0] = str(Fraction(point[0][0][0]) + 1)
    rejects(quartic, i, o, point)
    b = data["sections"]
    idx = obj.index(b)
    S = e["S"][1:]
    supp = extra_primes(idx, S, data["support"])
    assert len(supp) == 1
    rejects(extra_primes, idx, S, [])
    basis = [-1] + S + supp
    certify(o, T, b, K, basis, data["chars"], data["h"])
    rejects(certify, o, T, b, K, basis, data["chars"], -data["h"])
    chars = dict(data["chars"])
    chars.pop(next(iter(chars)))
    rejects(certify, o, T, b, K, basis, chars, data["h"])
    altered = deepcopy(data)
    row = altered["sections"][2][0]
    row[0] = str(Fraction(row[0]) + 1)
    rejects(obj.rebuild, altered)
    print(i, "rejected five corruptions", flush=True)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    for i in SIXTH:
        corruptions(i)
