"""Simultaneous balancing of 16 polar matrices, retaining the inverse change to the input."""

from block_reduce11 import Z, I, read, save, load, rows, data


def norm(F):
    return sum(x * x for A in F for x in A.entries())


def run(stem):
    r = read(stem + "_short")
    B = load(r["dual"])
    F = [Z(64, 64, [I(x) for x in a]) for a in r["forms"]]
    v = norm(F)
    for k in range(24):
        print(
            "step",
            k,
            v.bit_length(),
            max(x.bit_length() for A in F for x in A.entries()),
            flush=True,
        )
        M = sum((A * A for A in F), Z(64, 64))
        _, U = M.lll(rep="gram", transform=True)
        assert abs(U.det()) == 1
        G = [U * A * U.transpose() for A in F]
        w = norm(G)
        if w >= v:
            break
        V, q = U.transpose().inv().numer_denom()
        assert q == 1
        B = V * B
        F, v = G, w
    assert abs(B.det()) == I(read(stem)["gain"])
    for T, A in zip(F, data(16), strict=True):
        assert B.transpose() * T * B == A
    save(
        stem + "_balanced",
        dict(dual=rows(B), forms=[[str(x) for x in A.entries()] for A in F]),
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError
    run("checkedjoin16")
