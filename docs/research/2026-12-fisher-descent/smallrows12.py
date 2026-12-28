"""Compute elementary divisors at the small primes from local changes of basis."""

from block_reduce11 import read, data, load, mod, I, save, rows, Z
from primeblock11 import eye
from index64 import small
from localiso11 import kernel, field, N
from sympy import primerange


def run():
    D = I(read("det12")[0])
    F = data(12)
    A = [(I(n), load(r)) for n, r in read("checkedprimes12") + read("blocks12big")]
    out = []
    for p in [t for t in primerange(2, 200000) if D % t == 0] + [203659]:
        matches = [(n, K) for n, K in A if n % p == 0]
        assert len(matches) <= 1
        n, K = matches[0] if matches else (I(1), eye(64))
        assert n == 1 or n % p == 0
        X = n
        while X % p == 0:
            X //= p
        assert X == 1
        G = [(K * mod(T, n * n * I(p) ** 8) * K.transpose()) / (n * n) for T in F]
        dims = small(G, p)
        assert len(dims) < 8
        out.append([p, dims])
        print("local", p, dims, flush=True)
        if not dims:
            continue
        U = kernel(G, p)
        R = [mod((U * T * U.transpose()) / p, p if p != 2 else 4) for T in G]
        save(f"at12_{p}", dict(U=rows(U), forms=[rows(B) for B in R]))
    save("smallrows12", out)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError
    run()
