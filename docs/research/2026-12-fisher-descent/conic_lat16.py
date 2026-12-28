"""Initial lattice for the Fisher 16 conic."""

from check_section16 import *
from reduce_comp16 import dual, rows, prodmat, signs, ev, nmod_mat, integral, hnf, R, Z


def om():
    O = [unemb(p.nfbasistoalg(nf, p.matid(8)[j])) for j in range(8)]
    assert O[0] == 1
    return O


def qlat():
    t, n = read("chosen_b16")
    n = int(n)
    P = t
    H = section(t)
    red, G = prime_data(H, n)
    a, b, c = G[0]
    d, e = G[1][1:]
    h = int(p.sqrt(p.Mod((b * b - a * d) % n, n)).lift())
    assert (h * h - b * b + a * d) % n == 0
    j = (b * c - a * e) * pow(h, -1, n) % n
    assert (j * j - c * c + a * G[2][2]) % n == 0
    O = om()
    coeff = [x * red(y) * pow(a, -1, n) % n for x in (a, b + h, c + j) for y in O]
    assert coeff[0] == 1
    X = Z(
        [
            [n if not i else -coeff[i]] + [int(i == j) for j in range(1, 24)]
            for i in range(24)
        ]
    )
    wt = [
        max(1, int(max(abs(ev(x, s)) for s in signs))) * u for u in (1, 1, P) for x in O
    ]
    C = Z([[v * a for v, a in zip(row, wt)] for row in X.tolist()]).lll()
    X = Z([[v // a for v, a in zip(row, wt)] for row in C.tolist()])
    assert abs(X.det()) == n and all(
        sum(x * y for x, y in zip(row, coeff)) % n == 0 for row in X.tolist()
    )

    def toM(row):
        return [
            sum(int(k) * v for k, v in zip(row[i : i + 8], O)) for i in range(0, 24, 8)
        ]

    U = list(map(toM, X.tolist()))
    print("lat", max(x.bit_length() for x in X.entries()), flush=True)
    W = prodmat(H, U)
    C = rows(W)
    V, F = dual(C.transpose())
    print("gram", max(x.bit_length() for x in F.entries()), flush=True)
    F, A = F.lll(transform=True)
    V = R(A) * V
    print("reduced", max(x.bit_length() for x in F.entries()), flush=True)
    assert V.det() != 0 and V * C.transpose() == R(F)
    return U, H, F, V


def radical(X, p):
    W = nmod_mat([[int(x) % p for x in row] for Y in X for row in Y.tolist()], p)
    N, k = W.nullspace()
    return Z([[int(N[j, i]) for j in range(24)] for i in range(k)]) if k else None


def step(F, p):
    U = radical(F, p)
    if U is None:
        return
    V = U.transpose()
    X = [U * G * V for G in F]
    W = nmod_mat([[int(x // p) % p for x in row] for Y in X for row in Y.tolist()], p)
    N, k = W.nullspace()
    if not k:
        return
    Y = Z([[int(N[j, i]) for j in range(U.nrows())] for i in range(k)]) * U
    H = hnf(Z(Y.tolist() + [[p * int(i == j) for i in range(24)] for j in range(24)]))
    assert int(H.det()) == p ** (24 - k)
    return H, k


def run():
    U, H, F, V = qlat()
    forms = [Z(24, 24, row) for row in F.tolist()]
    S = R([[int(i == j) for j in range(24)] for i in range(24)])
    for l in primes:
        total = 0
        while (res := step(forms, l)) is not None:
            J, k = res
            S = R(J) * S / l
            forms = [(J * G * J.transpose()) / (l * l) for G in forms]
            total += k
        print(l, "index exponent", total)
    J, g = integral(S)
    A = g * R(J.lll())
    Y = [A * R(24, 24, row) * A.transpose() for row in F.tolist()]
    assert all(v.denominator == 1 for y in Y for v in y.entries())
    B, T = Z([[int(v) for v in y.entries()] for y in Y]).lll(transform=True)
    V = R(T) * V
    W = [
        [sum(x * z for x, z in zip(col, row)) for col in zip(*U)] for row in A.tolist()
    ]
    # Verify the final change from scratch, without using divisibility or LLL claims.
    assert R([[v for x in row for v in entries(x)] for row in W]).det() != 0
    assert V.det() != 0 and V * rows(prodmat(H, W)).transpose() == R(B)
    print("final maximum coefficient bits", max(x.bit_length() for x in B.entries()))
    return W, [Z(24, 24, row) for row in B.tolist()], V


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    run()
