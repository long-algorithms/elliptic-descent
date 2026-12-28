"""Determine the parts of the polar quotient supported on the large moduli."""

from block_reduce11 import data, load, read, mod, null, I, Z, rows, save
from primeblock11 import eye
from math import prod


def check(m, H, W, F):
    V = Z([r for r in mod(H, m).tolist() if any(r)])
    A = null((W * H.transpose()) / m, m)
    if not A.nrows():
        return A
    Y = A * H
    if V.nrows():
        P = Z([r for T in F for r in (V * T * Y.transpose()).tolist()])
        B = null(P / (m * m), m)
        if not B.nrows():
            return Z(0, 64)
        A = mod(B * A, m)
    Q = A * H
    print("testing", m.bit_length(), A.nrows(), flush=True)
    P = Z([r for T in F for r in (Q * T * Q.transpose()).tolist()])
    J = mod(P / (m**3), m)
    assert null(J, m).nrows() == 0
    k = A.nrows()
    space = Z(16, k * k, J.entries())
    dim = 16 - null(space.transpose(), m).nrows()
    print("span", m.bit_length(), dim, flush=True)
    save(f"restrict12_{m.bit_length()}", dict(A=rows(A), J=rows(J)))
    return A


def run():
    W = load(read("wblock12"))
    F = data(12)
    L = [(I(m), load(H)) for m, H in read("blocks12big")]
    t = I(read("supp12")[3])
    for m, H in L:
        while t % m == 0:
            t //= m
    assert t.is_square()
    s = t.sqrt()
    L.append((s, eye(64) * s))
    prod0 = I(1)
    for m, H in L:
        assert m.gcd(prod0) == 1
        prod0 *= m
    D = I(read("det12")[0])
    from sympy import primerange

    for p in primerange(2, 200000):
        while not D % p:
            D //= p
    while D > 1:
        g = D.gcd(prod0)
        assert g > 1
        D //= g
    out = []
    for m, H in sorted(L, key=lambda t: t[0]):
        T = check(m, H, W, F)
        print("result", m.bit_length(), T.nrows(), flush=True)
        out.append([str(m), T.nrows()])
    save("largerows12", out)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError
    run()
