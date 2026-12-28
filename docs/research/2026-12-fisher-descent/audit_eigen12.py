"""Check the extra local lattices directly on the original sixteen forms."""

from block_reduce11 import read, load, save, data, mod, I, Z, rows
from primeblock11 import eye
from math import prod
from index64 import small
from localiso11 import field, N, kernel


def run():
    F = data(12)
    bases = [(I(n), load(K)) for n, K in read("checkedprimes12") + read("blocks12big")]
    primes = set()
    total = I(1)
    out = []
    for p, steps, U, b in read("localiso12"):
        assert p not in primes and I(p).is_prime()
        primes.add(p)
        n, K = next(((m, H) for m, H in bases if m % p == 0), (I(1), eye(64)))
        assert I(b) == n
        H = load(U)
        e = I(p) ** len(steps)
        gain = I(p) ** sum(steps)
        assert abs(H.det()) * gain == abs(K.det()) * e**64
        N0, d = H.inv().numer_denom()
        E = (e * K * N0) / d
        assert E * H == e * K
        total *= gain
        m = n * e
        # Reduce modulo m^2 times p^8 before multiplication.
        P = [H * mod(T, m * m * I(p) ** 8) * H.transpose() for T in F]
        G = [T / (m * m) for T in P]
        assert all(m * m * A == T for A, T in zip(G, P, strict=True))
        if p == 2:
            assert all(all(A[i, i] % 2 == 0 for i in range(64)) for A in G)
        dims = small(G, p)
        assert len(dims) < 8
        print(p, dims, flush=True)
        out.append([p, dims])
        if not dims:
            continue
        U = kernel(G, p)
        R = [mod((U * T * U.transpose()) / p, p if p != 2 else 4) for T in G]
        save(f"left12_{p}", dict(U=rows(U), forms=[rows(A) for A in R]))
    assert primes == {p for p, d in read("smallrows12") if d}
    print(
        "gain",
        total.bit_length(),
        "combined",
        (total * I(read("checkedjoin12")["gain"])).bit_length(),
        flush=True,
    )
    save("residual_small12", dict(gain=str(total), counts=out))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError
    run()
