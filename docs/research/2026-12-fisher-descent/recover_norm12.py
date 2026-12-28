"""Rational restriction for the second normalization on Fisher 12."""

from flint import fmpq_mat
from check_reduce2 import M, delta, q, entries, unpack, read, congruence
from norm_small12 import reduced, multiply
from recover_point12 import det3, integral, solve
from half2_12 import point


def restriction():
    Y = [[unpack(x) for x in row] for row in read("norm_slice12")]
    assert len(Y) == 3 and all(len(row) == 3 for row in Y) and det3(Y) != 0
    (a, b), (_, c) = reduced()
    O = M(0)
    G = [[a, b, O], [b, c, O], [O, O, M(-1)]]
    H = [[-c, b, O], [b, -a, O], [O, O, a * c - b * b]]
    assert multiply(G, H) == [
        [det3(G) if i == j else O for i in range(3)] for j in range(3)
    ]
    U = [[M(delta * q) * v for v in row] for row in congruence(H, Y)]
    assert all(not any(entries(x)[1:]) for row in U for x in row)
    A, _ = integral(fmpq_mat([[entries(x)[0] for x in row] for row in U]))
    assert A.det() and max(x.bit_length() for x in A.entries()) == 7904
    return Y, G, H, A


def run():
    Y, G, H, A = restriction()
    x = multiply([point(read("norm_point12"))], G)[0]
    # Recover projective coordinates on the rational restriction.
    v = [det3(Y[:i] + [x] + Y[i + 1 :]) for i in range(3)]
    g = next(t for t in v if t != 0)
    v = [t / g for t in v]
    assert all(t.b == 0 and t.a.b == 0 for t in v)
    assert sum(v[i] * v[j] * int(A[i, j]) for i in range(3) for j in range(3)) == 0
    print("Rational ternary and archived quadratic-field point verified", flush=True)
    v = solve(A, "norm_aux12")
    y = multiply([[M(t) for t in v]], Y)[0]
    assert congruence(H, [y]) == [[M(0)]]
    x = multiply([y], H)[0]
    assert x[2] != 0 and congruence(G, [x]) == [[M(0)]]
    print("Reconstructed an octic norm solution from a rational solve")
    return x


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    run()
