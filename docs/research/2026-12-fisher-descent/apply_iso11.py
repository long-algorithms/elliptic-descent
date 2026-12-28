"""Combine the verified local isotropic directions and transport every polar matrix."""

from block_reduce11 import Z, I, rows, load, read, save, mod, hnf, data
from primeblock11 import eye
from math import prod


def run(
    start="checkedjoin16_balanced",
    witness="isotropic16",
    end="joined_iso16",
    powers=False,
):
    d = read(start)
    B = load(d["dual"])
    if powers:
        W = read(witness)
        L = [(I(p) ** len(k), load(r)) for p, k, r in W]
        gain = prod(I(p) ** sum(k) for p, k, r in W)
        assert all(
            abs(A.det()) * I(p) ** sum(k) == m**64
            for (m, A), (p, k, r) in zip(L, W, strict=True)
        )
    else:
        L = [(I(p), load(r)) for p, r in read(witness)]
        gain = prod(p ** R.nrows() for p, R in L)
    M = prod(p for p, _ in L)
    E = eye(64)
    H = hnf(Z((E * M).tolist() + [r for p, R in L for r in (R * (M // p)).tolist()]))
    assert abs(H.det()) * gain == M**64
    H = H.lll()
    Y, s = H.inv().numer_denom()
    assert M % s == 0
    D = Y * (M // s)
    assert H * D == M * E and abs(D.det()) == gain
    assert all(not any(mod(R * D, p).entries()) for p, R in L)
    C = D.transpose() * B
    assert abs(C.det()) == gain * abs(B.det())
    print(
        "denominator bits",
        M.bit_length(),
        "gain",
        gain.bit_length(),
        "total",
        abs(C.det()).bit_length(),
        flush=True,
    )
    out = []
    for j, (r, A) in enumerate(zip(d["forms"], data(16), strict=True)):
        G = Z(64, 64, [I(x) for x in r])
        T = (((H * G) / M) * H.transpose()) / M
        assert T == T.transpose() and all(T[i, i] % 2 == 0 for i in range(64))
        assert C.transpose() * T * C == A
        print(j, max(x.bit_length() for x in T.entries()), flush=True)
        out.append([str(x) for x in T.entries()])
    save(end, dict(dual=rows(C), forms=out))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError
    run()
