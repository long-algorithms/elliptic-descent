"""Transport the local enlargements to the reduced integral basis and combine."""

from block_reduce11 import data, Z, I, read, save, load, rows, mod
from primeblock11 import eye
from crtblock11 import combine, lower
from math import prod


def generators(B):
    E = eye(64)
    for p, steps, r, n in read("localiso12"):
        m = I(p) ** len(steps)
        d = sum(steps)
        K = load(r)
        if p == 23059:
            T = load(read("quarticprime12"))
            J = lower(Z(T.tolist() + (p * E).tolist()))
            assert abs(J.det()) == I(p) ** 60
            K = J * K
            m *= p
            d += 4
        A = (K * B.transpose()) / I(n)
        assert I(n) * A == K * B.transpose()
        yield m, A, I(p) ** d


def run():
    B = load(read("checkedjoin12_dual"))
    blocks = list(generators(B))
    E = eye(64)
    L = [(m, lower(Z(mod(A, m).tolist() + (m * E).tolist()))) for m, A, _ in blocks]
    H, M = combine(L, "lastlayer12", center=True)
    H = H.lll()
    N, q = H.inv().numer_denom()
    assert M % q == 0
    D = N * (M // q)
    gain = prod(g for _, _, g in blocks)
    assert H * D == M * E and abs(D.det()) == gain
    for m, A, _ in blocks:
        assert not any(mod(A * D, m).entries())
    C = D.transpose() * B
    assert abs(C.det()) == I(read("checkedjoin12")["gain"]) * gain
    print("index", gain.bit_length(), abs(C.det()).bit_length(), flush=True)
    T = read("checkedjoin12_short")
    assert B == load(T["dual"])
    out = []
    for j, (s, G) in enumerate(zip(T["forms"], data(12), strict=True)):
        A = Z(64, 64, [I(x) for x in s])
        R = ((H * A) / M) * H.transpose() / M
        assert R == R.transpose() and all(R[t, t] % 2 == 0 for t in range(64))
        assert C.transpose() * R * C == G
        print(j, max(x.bit_length() for x in R.entries()), flush=True)
        out.append([str(x) for x in R.entries()])
    save("maximal12", dict(dual=rows(C), forms=out))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError
    run()
