"""Replay the final number-field conic solve from its rational restriction."""

from math import isqrt
from flint import fmpz_mat as Z, fmpq_mat as R
from check_reduce2 import (
    K,
    M,
    delta,
    unpack,
    entries,
    read,
    congruence,
    inputs,
    verify,
    d,
)
from section12 import section, p
from rebuild_reduce2 import integral


def det3(X):
    a, b, c = X
    return (
        a[0] * (b[1] * c[2] - b[2] * c[1])
        + a[1] * (b[2] * c[0] - b[0] * c[2])
        + a[2] * (b[0] * c[1] - b[1] * c[0])
    )


def restriction():
    Y = [[unpack(x) for x in row] for row in read("rational_section12")]
    assert len(Y) == 3 and all(len(row) == 3 for row in Y) and det3(Y) != 0
    H = section(verify(*inputs())[1])
    D = det3(H)
    U = [[M(delta) * x / D for x in row] for row in congruence(H, Y)]
    assert all(not any(entries(x)[1:]) for row in U for x in row)
    A, _ = integral(R([[entries(x)[0] for x in row] for row in U]))
    assert A.det() and max(x.bit_length() for x in A.entries()) == 3085
    return Y, H, A


def check_archived(Y, H, A):
    x = list(map(unpack, read("conic_point12")))
    # Cramer's rule up to a common scalar. Projectively the point is over K.
    v = [det3(Y[:i] + [x] + Y[i + 1 :]) for i in range(3)]
    g = next(t for t in v if t != 0)
    v = [t / g for t in v]
    assert all(t.b == 0 and t.a.b == 0 for t in v)
    assert sum(v[i] * v[j] * int(A[i, j]) for i in range(3) for j in range(3)) == 0
    assert congruence(H, [x]) == [[M(0)]]
    print("Rational restriction and projective quadratic-field coordinates verified")


def solve(A, auxiliary="section_aux12"):
    # Discovery only. Auxiliary factors assist PARI. Check every answer exactly.
    G = p.matrix(3, 3, [int(x) for x in A.entries()])
    adj = Z(G.matadjoint().python())
    C = Z([row + [0] for row in adj.tolist()] + [[0, 0, 0, d]])
    extras = [
        int(x) for x in (read(auxiliary) if isinstance(auxiliary, str) else auxiliary)
    ]
    added = []
    try:
        for l in extras:
            assert p.ispseudoprime(l) and A.det() % l == 0
            if l not in p.addprimes():
                p.addprimes(l)
                added.append(l)
        w = p.matrix(4, 4, [int(x) for x in C.entries()]).qfsolve()
    finally:
        for l in added:
            p.removeprimes(l)
    assert w.type() == "t_COL" and w[3] != 0
    x = Z([[int(y)] for y in w[:3]])
    assert x.transpose() * adj * x == Z([[-d * int(w[3]) ** 2]])
    S, T = x.hnf(transform=True)
    U = Z(T.tolist()[1:]).lll()
    assert U * x == Z(2, 1) and U.rank() == 2
    B = U * A * U.transpose()
    s = isqrt(-int(B.det()) // d)
    assert s * s * d == -int(B.det()) and B[0, 0]
    v = [K(B[0, 0] * b - B[0, 1] * a, s * a) for a, b in U.transpose().tolist()]
    assert (
        any(v) and sum(v[i] * v[j] * A[i, j] for i in range(3) for j in range(3)) == 0
    )
    return v


def run():
    Y, H, A = restriction()
    check_archived(Y, H, A)
    v = solve(A)
    x = [sum(M(a) * b for a, b in zip(v, col)) for col in zip(*Y)]
    assert any(a != 0 for a in x) and congruence(H, [x]) == [[M(0)]]
    print("Replayed the rational solve and reconstructed a nonzero conic point")
    return x


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    run()
