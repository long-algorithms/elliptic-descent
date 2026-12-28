"""Check the lattice and finite group code on independent examples."""

from jet_search import value, search, candidates, prod, product
from reduction_group import finite, image
from marked_search import intersection, residue_rows
from math import gcd


def canon(v):
    return tuple(v if next(a for a in v if a) > 0 else [-a for a in v])


def modpt(v, p):
    h = pow(next(a for a in v if a % p), -1, p)
    return tuple(h * a % p for a in v)


def embed(P, p):
    if P is None:
        return (0, 0, 1, 0)
    x, y = P
    return (1, x, x * x % p, y)


def add(P, Q, a, p):
    if P is None:
        return Q
    if Q is None:
        return P
    x, y = P
    u, v = Q
    if x == u and (y + v) % p == 0:
        return None
    m = (3 * x * x + a) * pow(2 * y, -1, p) if P == Q else (v - y) * pow(u - x, -1, p)
    X = (m * m - x - u) % p
    return X, (m * (x - X) - y) % p


def group_test(forms, a, b, p):
    E = [None] + [
        (x, y)
        for x in range(p)
        for y in range(p)
        if (y * y - x**3 - a * x - b) % p == 0
    ]
    B = list(finite(forms, p))
    assert sorted(B) == sorted(embed(P, p) for P in E)
    for O in E:
        L = set(E)
        for _ in range(3):
            L = {add(P, P, a, p) for P in L}
        assert image(forms, p, B, embed(O, p)) == sorted(
            embed(add(P, O, a, p), p) for P in L
        )
    return len(E)


def run():
    tested = 0
    for a, b in [(-1, 1), (-5, 4), (0, 1), (1, -1)]:
        forms = [[0, 0, 1, 0, -1, 0, 0, 0, 0, 0], [-b, -a, 0, 0, 0, -1, 0, 0, 0, 1]]
        H = 7
        exact = {
            canon(v)
            for v in product(range(-H, H + 1), repeat=4)
            if gcd(*v) == 1
            and v[0] * v[2] == v[1] ** 2
            and v[3] ** 2 == v[1] * v[2] + a * v[0] * v[1] + b * v[0] ** 2
        }
        primes = [p for p in [11, 13, 17, 19, 23, 29] if (4 * a**3 + 27 * b**2) % p]
        for p in primes:
            tested += group_test(forms, a, b, p)
            for e in [1, 2]:
                assert set(search(forms, p, e, H)["points"]) == exact
        # Include points with an inflection in the chosen embedding.
        for v in exact:
            P = primes[:3]
            M = prod(P) ** 3
            rows = [residue_rows(forms, p, modpt(v, p)) * (M // p**3) for p in P]
            L, J = intersection(rows, M)
            assert v in {canon(w) for w in candidates(L, J, H, True)}
    print("all comparisons passed for", tested, "finite-field origins")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    run()
