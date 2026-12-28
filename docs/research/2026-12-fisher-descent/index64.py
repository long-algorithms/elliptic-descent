"""Determine the residual index by modular column enlargement."""

from block_reduce11 import I, Z, mod, hnf, read, save, load, modulus
from primeblock11 import eye
from shrink11 import kernel
from math import prod
from sympy import primerange


def small(F, p):
    for prec in [4, 10, 22, 46]:
        A = [mod(r, I(p) ** prec) for r in F]
        dims = []
        for _ in range(prec):
            U = kernel(A, p)
            if U is None:
                return dims
            k = U.nrows()
            H = hnf(Z(U.tolist() + (eye(64) * p).tolist()))
            assert prod(H[j, j] for j in range(64)) == p ** (64 - k)
            T = [r * H.transpose() for r in A]
            assert all(not any(mod(r, p).entries()) for r in T)
            dims.append(k)
            A = [mod(r / p, I(p) ** (prec - len(dims))) for r in T]
    raise ArithmeticError


def main():
    D = abs(load(read("wblock16")).det())
    M = I(read("checkedjoin16")["M"])
    gain = I(read("checkedjoin16")["gain"])
    assert not D % gain
    d = D // gain
    G = [Z(64, 64, [I(x) for x in r]) for r in read("checkedjoin16_short")["forms"]]
    for A in G[:2]:
        d = d.gcd(abs(A.det()))
    out = []
    for p in primerange(2, 200000):
        if d % p:
            continue
        dims = small(G, p)
        assert d % I(p) ** sum(dims) == 0
        print(p, dims, flush=True)
        out.append([p, dims])
        while d % p == 0:
            d //= p
    a, c, b = [modulus(j) for j in [0, 4, 5]]
    assert d == a**20 * c**6 * b**24
    assert M.gcd(a) == 1
    r = d * prod(I(p) ** sum(u) for p, u in out)
    print("index bits", r.bit_length(), flush=True)
    save("residual16", dict(index=str(r), small=out))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError
    main()
