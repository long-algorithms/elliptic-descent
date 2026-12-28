"""Local lattice saturation at the smaller factors of the compressed row index."""

from block_reduce11 import data, mod, null, save, read, rows, load, I, Z, hnf, modulus
from math import prod
from shrink11 import kernel
from sympy import primerange


def eye(n):
    return Z([[int(i == j) for i in range(n)] for j in range(n)])


def halfstep(F, p):
    U = kernel(F, int(p))
    if U is None:
        return None
    T = Z([r for a in F for r in (U * a * U.transpose()).tolist()])
    assert not any(mod(T, p).entries())
    V = kernel([T / p], int(p))
    if V is None:
        return None
    B = mod(V * U, p)
    if p == 2:
        G = [B * a * B.transpose() for a in F]
        C = kernel([Z([[int(A[k, k] // 4) for k in range(B.nrows())] for A in G])], 2)
        if C is None:
            return None
        B = mod(C * B, 2)
    H = hnf(Z(B.tolist() + (eye(64) * p).tolist()))
    assert prod(H[k, k] for k in range(64)) == p ** (64 - B.nrows())
    return H


def local(F, p):
    prec = 32 if p < 12 else 10
    while True:
        K = eye(64)
        L = [mod(A, p ** (prec + 1)) for A in F]
        for j in range(prec // 2):
            H = halfstep(L, p)
            if H is None:
                return K, p**j
            K = H * K
            T = [H * A * H.transpose() for A in L]
            assert all(not any(mod(A, p * p).entries()) for A in T)
            L = [mod(A / (p * p), p ** (prec - 2 * j - 1)) for A in T]
        prec *= 2
        assert prec <= 128


def main():
    F = data(16)
    D = I(abs(load(read("wblock16")).det()))
    out = []
    for p in primerange(2, 200000):
        if D % p:
            continue
        K, n = local(F, I(p))
        print(p, n, n**64 // prod(K[k, k] for k in range(64)), flush=True)
        if n > 1:
            out.append([str(n), rows(K)])
    save("checkedprimes16", out)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError
    main()
