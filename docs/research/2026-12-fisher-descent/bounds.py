"""Compare the rational squareclass descent with a separate PARI 2-descent."""

import json

from cypari import pari as gp

from quadratic_descent import bound, model, sf


def run():
    gp.allocatemem(400000000, silent=True)
    gp.setrand(31)
    ec = json.load(open("fisher.json"))
    base = ec["base"]["a"]
    d = ec["d"]
    assert (
        gp(f"ellminimalmodel(elltwist(ellinit({base}),quaddisc({d})))[1..5]").python()
        == ec["curve"]
    )
    for a, t, r in [(base, 10, 4), (ec["curve"], 2, 2)]:
        e = gp.ellinit(a)
        A, B = model(a)
        assert e.elltors()[0] == t
        assert sf(B) != 1 and sf(A * A - 4 * B) == d
        cap = bound(A, B)
        n = len(e.ell2cover())
        assert cap == r == n - 1
        print(
            "Torsion order",
            t,
            "2-Selmer dimension",
            n,
            "rank upper bound",
            r,
            "sign",
            e.ellrootno(),
        )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions are required")
    run()
