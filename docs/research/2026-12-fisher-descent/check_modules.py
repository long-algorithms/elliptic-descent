"""Independently check the two modules and their pairings using the small polar files."""

from transport_order import (
    rational,
    read,
    Z,
    I,
    R,
    Q,
    prod,
    sys,
    profile,
    forms,
    rows,
    save,
)
from sympy import primerange
from math import gcd


def run(i):
    m = read(f"integral_system{i}")
    y, b = map(rational, [m["dual"], m["change"]])
    F = forms(i)
    X = Z([g.entries() for g in F])
    G = [Z(64, 64, list(map(I, r))) for r in m["forms"]]
    assert len(G) == 16 and y.det() and b.det()
    assert all(
        g == g.transpose() and all(not g[j, j] % 2 for j in range(64)) for g in G
    )
    assert b * R(X) == R([(y.transpose() * R(g) * y).entries() for g in G])
    print("largest", max(x.bit_length() for g in G for x in g.entries()), flush=True)
    s = read(f"order_action{i}")
    O = rational(read(f"pari_order{i}"))
    T = O * R([[Q(I(z), I(q)) for z in r] for q, r in s["variables"]])
    A = O * R(Z([list(map(I, r)) for r in s["values"]]))
    Yi = y.inv()
    Bi = b.inv()
    C = Z([g.entries() for g in G])
    vlist = []
    wlist = []
    for u, v in zip(T.tolist(), A.tolist(), strict=True):
        U, q = (y * R(64, 64, u) * Yi).numer_denom()
        V, d = (b * R(16, 16, v) * Bi).numer_denom()
        assert q == d == 1 and (V * C) == Z([(g * U).entries() for g in G])
        vlist.append(U.entries())
        wlist.append(V.entries())
    print("all actions and forms verified", flush=True)
    save(f"module_actions{i}", dict(variables=rows(Z(vlist)), values=rows(Z(wlist))))
    H = profile(G)
    D = prod(H)
    print("polar bits", D.bit_length(), flush=True)
    for p in primerange(2, 500000):
        if D % p:
            continue
        nums = []
        for x in H:
            a = 0
            while x % p == 0:
                x //= p
                a += 1
            if a:
                nums.append(a)
        D //= p ** sum(nums)
        print(p, len(nums), max(nums), sum(nums), flush=True)
    if i == 12:
        a = next(int(m) for m, k in read("largerows12") if k == 16)
        assert D == a**16
    else:
        assert D == 1
    print("done", flush=True)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError
    run(int(sys.argv[1]))
