"""Enlarge the variable lattice across an entire residual component by changing the equations."""

from block_reduce11 import rows, read, save, I, Z, mod
from residual_algebra import restrict, test
from primeblock11 import eye
from adjjoin import factors
import sys


def adjust(F, m, d):
    k = 6 * d
    P = restrict(F, m, k, False)
    E = Z([[I(int(z)) for z in r] for r in test(m, P, d, False).tolist()])
    W = eye(16)
    for j in range(16):
        for l in range(d):
            W[j, l] = m * (j == l) if j < d else -E[j, l]
    assert abs(W.det()) == m**d
    X = Z(16, k * k, P.entries())
    assert not any(mod(W * X, m).entries())
    print("row adjustments", m.bit_length(), d, flush=True)
    Z0 = Z(16, 4096, [z for g in F for z in g.entries()])
    G = [Z(64, 64, r) for r in (W * Z0).tolist()]
    Q, A = restrict(G, m, k + d, False, with_kernel=True)
    assert not any(Q.entries())
    print("additional variable dimensions", k + d, flush=True)
    save("adjust" + str(m.bit_length()), dict(m=str(m), W=rows(W), A=rows(A)))


def run(i):
    F = [Z(64, 64, list(map(I, r))) for r in read(f"maximal{i}")["forms"]]
    assert len(F) == 16
    for m, d in factors(i):
        adjust(F, m, d)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError
    run(int(sys.argv[1]))
