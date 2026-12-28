"""Rational lattice of the second norm conic and determinant rescaling."""

from norm_comp16 import reduced
from section_field16 import M, nf, p, emb, unemb, det3, entries, unpack, nm
from conic_lat16 import om
from reduce_comp16 import dual, R, Z, hnf, integral, rows, ev, signs, SMALL
from math import isqrt, prod

F = reduced()
H = [F[0] + [M(0)], F[1] + [M(0)], [M(0), M(0), M(-1)]]
from conic_lat16 import step, prodmat
from reduce_comp16 import split_factors, HnfDual

small = sorted(set(SMALL + [233, 5531, 8539, 35094717199, 1181]))


def data0():
    O = om()
    U = [[v if i == j else M(0) for j in range(3)] for i in range(3) for v in O]
    C = rows(prodmat(H, U))
    R0, T = dual(C.transpose())
    B, Lt = T.lll(transform=True)
    A = [Z(24, 24, v) for v in B.tolist()]
    return U, A, R(Lt) * R0


def val0(F):
    T = Z([r for z in F for r in z.tolist()])
    Y = hnf(T).snf()
    return [int(Y[i, i]) for i in range(Y.nrows())]


def vp(x, t):
    n = 0
    while x % t == 0:
        n += 1
        x //= t
    return n


def check(F):
    D = val0(F)
    print([x.bit_length() for x in D])
    for a in split_factors(D + small):
        if a > 10**6:
            print(a.bit_length(), [vp(x, a) for x in D if x % a == 0], p.ispower(a))


def saturate():
    U, F, C = data0()
    D = val0(F)
    a = prod(y for y in split_factors(D + small) if y > 10**6 and isqrt(y) ** 2 == y)
    n = isqrt(a)
    assert n * n == a
    Y = HnfDual(Z([r for f in F for r in f.tolist()]).transpose(), n)
    w = [max(1, int(max(abs(ev(x, s)) for s in signs))) for x in om()]
    scale = int(
        max(
            abs(ev(F0, s)) ** 0.5 for s in signs for row in globals()["F"] for F0 in row
        )
    )
    wt = [x * max(1, scale) for x in w] * 2 + w
    L0 = Z([[a * b for a, b in zip(row, wt)] for row in Y.tolist()]).lll()
    Y = Z([[a // b for a, b in zip(row, wt)] for row in L0.tolist()])
    X = R(Y) / n
    F = [Y * f * Y.transpose() / (n * n) for f in F]
    check(F)
    for l in small:
        total = 0
        while (res := step(F, l)) is not None:
            J, k = res
            X = R(J) * X / l
            F = [J * f * J.transpose() / (l * l) for f in F]
            total += k
        if total:
            print(l, total, flush=True)
    J, g = integral(X)
    B = Z([[a * b for a, b in zip(row, wt)] for row in J.tolist()]).lll()
    J = Z([[a // b for a, b in zip(row, wt)] for row in B.tolist()])
    X = R(J) * g
    W = [
        [sum(a * b for a, b in zip(col, row)) for col in zip(*U)] for row in X.tolist()
    ]
    T = rows(prodmat(H, W))
    Y, Fs = dual(T.transpose())
    Fs, N = Fs.lll(transform=True)
    print("max", max(t.bit_length() for t in Fs.entries()), flush=True)
    assert X.det() != 0 and R(N) * Y * T.transpose() == R(Fs)
    return W, [Z(24, 24, row) for row in Fs.tolist()], R(N) * Y


def change(W):
    V = p.matrix(3, 24, [emb(x) for col in zip(*W) for x in col])
    A, L = p.nfhnf(nf, [V, [1] * 24])
    print(A.matsize(), len(L), flush=True)
    J = p.idealhnf(nf, p(1))
    for a in L:
        J = p.idealmul(nf, J, a)
    C = rows(prodmat(H, W))
    E, h0 = integral(C)
    base = hnf(E)
    I = p.idealhnf(nf, emb(unpack([h0 * x for x in base.tolist()[0]])))
    for row in base.tolist()[1:]:
        I = p.idealadd(nf, I, emb(unpack([h0 * x for x in row])))
    J = p.idealdiv(nf, J, I)

    t = p.idealmin(nf, J) if hasattr(p, "idealmin") else p.idealshort(nf, J)
    print("short", t.type(), flush=True)
    if t.type() == "t_COL":
        t = p.nfbasistoalg(nf, t)
    C = unemb(t)
    assert A[0, 0] == 1 and A[1, 1] == 1 and A[2, 2] == 1
    u = det3(H) * C * C
    print(
        "scale",
        max(x.denominator.bit_length() for x in entries(u)),
        max(x.numerator.bit_length() for x in entries(u)),
        flush=True,
    )
    print("norm", str(p.factor(p(str(nm(u))), 100000))[:375], flush=True)
    assert C != 0 and u != 0
    return u


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    W, Fs, C = saturate()
    v = change(W)
