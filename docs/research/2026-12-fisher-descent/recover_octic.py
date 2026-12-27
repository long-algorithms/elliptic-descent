"""Check an integral point on the octic and project it to the original twist."""

from math import gcd
import json
import sys
from recover import quad, recover


def project_octic(y):
    assert len(y) == 8 and any(y)
    data = json.load(open("octic.json"))
    assert all(quad(q, y) == 0 for q in data["quadrics"])
    v = [quad(u, y) for u in data["map"]]
    g = gcd(*v)
    assert g
    return recover(2, -13178340870, 138, [j // g for j in v])


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    print(*project_octic(list(map(int, sys.argv[1:]))))
