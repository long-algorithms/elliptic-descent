"""Check the rank changes in a discarded trial at the third base for Fisher 12."""

from block_reduce11 import I, Z, read, load, data, mod, null
from residual_algebra import test
from primeblock11 import eye
from crtblock11 import lower


def layer(G, m, k):
    T = sum((B * (j + 1) for j, B in enumerate(G)), Z(64, 64))
    A = null(T, m)
    assert A.nrows() == k and all(
        not any(mod(g * A.transpose(), m).entries()) for g in G
    )
    Q = Z([r for g in G for r in (A * g * A.transpose()).tolist()])
    assert not any(mod(Q, m).entries())
    return A, Q / m


def run():
    m = I(next(m for m, k in read("largerows12") if k == 16))
    F = data(12)
    P = load(read("restrict12_158")["J"])
    E = Z([[I(int(t)) for t in r] for r in test(m, P, 8, False).tolist()])
    W = eye(16)
    for j in range(16):
        for l in range(8):
            W[j, l] = m * (j == l) if j < 8 else -E[j, l]
    assert abs(W.det()) == m**8
    X = Z(16, 4096, [z % m**5 for g in F for z in g.entries()])
    G = [Z(64, 64, r) for r in (W * X).tolist()]
    A, Q = layer(G, m, 32)
    U = null(Q, m)
    assert U.nrows() == 16
    R = mod(U * A, m)
    H = lower(Z(R.tolist() + (eye(64) * m).tolist()))
    assert abs(H.det()) == m**48
    D = [H * B * H.transpose() for B in G]
    assert all(not any(mod(g, m**2).entries()) for g in D)
    A, Q = layer([g / (m * m) for g in D], m, 16)
    assert null(Q, m).nrows() == 0
    assert 16 - null(Z(16, 16**2, Q.entries()).transpose(), m).nrows() == 8
    print("kernel 32, radical 16, new kernel 16, new span 8")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError
    run()
