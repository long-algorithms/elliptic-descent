"""Check all local image sizes and Taylor coefficients by independent tests."""

from marked_search import local_data
from reduction_group import finite, chart, image
from jet_search import value, jet, reorder, prod
from cypari2 import Pari
from math import gcd
import json


def audit(i):
    p = Pari()
    E = p.ellinit(json.load(open(f"lfour{i}_1.json"))[0]["curve"])
    totals = [0, 0]
    forms, M, choices, sizes = local_data(i, 0)
    seeds = json.load(open(f"seeds{i}.json"))
    masks = []
    for q, N, c in sizes:
        assert int(E[11]) % q and N == p.ellcard(E, q)
        assert c * prod(gcd(8, int(u)) for u in p.ellgroup(E, q)) == N
        base = list(finite(forms, q))
        sets = [image(forms, q, base, tuple(pt)) for pt, _ in seeds[str(q)]]
        assert all(len(S) == c for S in sets)
        assert all(not (set(S) & set(T)) or S == T for S in sets for T in sets)
        masks.append(tuple(sets.index(S) for S in sets))
        for x in base:
            o = chart(forms, q, x)
            fg = [reorder(f, o) for f in forms]
            L, J = jet(*fg, q, q, x[o[1]], x[o[2]], x[o[3]])
            h, a, b = J.tolist()[:3]
            # Check the degree-0,1,2 coefficients using evaluations at 0,1,-1.
            # Higher terms vanish modulo q^3 since q divides a and q^2 divides b.
            for t in [0, 1, -1]:
                w = [int(z + t * y + t * t * u) for z, y, u in zip(h, a, b)]
                assert all(value(f, w) % q**3 == 0 for f in fg)
            assert abs(L.det()) % q**6 == 0
            totals[0] += 1
            totals[1] += abs(L.det()) > q**6
    for k in range(1, 4):
        assert local_data(i, k)[3] == sizes
    unique = len(set(zip(*masks)))
    assert unique == (4 if i == 12 else 2)
    print(i, masks, unique, "distinct products")
    print(i, totals, "points and exceptional determinants")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    for i in (12, 16):
        audit(i)
