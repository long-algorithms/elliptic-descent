"""Adversarial checks on the model, lift and both lattice implementations."""

import json
from itertools import combinations
from copy import deepcopy
from audit7 import verify_companion, verify_prod, verify_places
from audit_octic import check
from jets8 import jet
from dual8 import dual
from search8 import run
from flint import fmpz_mat
from residue import J


def rejects(test, *args):
    try:
        test(*args)
    except AssertionError:
        return
    raise AssertionError(f"damaged input accepted by {test.__name__}")


def plant():
    # Rational normal curve [1,t,...,t^7]. Keep the first six recurrences.
    forms = []
    for i, j in combinations(range(7), 2):
        q = [0] * 36
        q[J.index((i, j + 1))] = 1
        q[J.index((i + 1, j))] = -1
        forms.append(q)
    forms = forms[:20]
    P = [2**i for i in range(8)]

    def lane(p):
        Y = [v % p for v in P]
        A = jet(Y, forms, p)
        Z = fmpz_mat(dual(Y, p, forms))
        assert all(a % p**7 == 0 for a in (A * Z.transpose()).entries())
        assert all(a % p**7 == 0 for a in (fmpz_mat([P]) * Z.transpose()).entries())
        return [A]

    a, b = lane(11), lane(13)
    hits = run(11, 13, a, b, 128, forms, 1)
    assert P in hits or [-v for v in P] in hits
    assert not run(11, 13, a, b, 127, forms, 1)
    print("Recovered planted point at the height boundary")


def damaged():
    o, l, r, u, q = [
        json.load(open(n))
        for n in (
            "cover8.json",
            "comp7.json",
            "lift7.json",
            "tspace.json",
            "octic.json",
        )
    ]
    d = deepcopy(q)
    d["map"][0][0] += 1
    rejects(check, u, o, d)
    d = deepcopy(l)
    d["transfer"][1][2] = "0"
    assert d != l
    rejects(verify_companion, o, d)
    d = deepcopy(r)
    d["A"][-1] = "1"
    rejects(verify_prod, o, l, d)
    d = deepcopy(r)
    d["points"]["3397291"] = "3"
    rejects(verify_places, o, l, d)
    print(
        "Damaged projection, companion, mixed product and incorrect local witness rejected"
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    plant()
    damaged()
