"""Verify the saturated rank-48 sections and their solubility over the coefficient fields."""

from fieldaction import read, save, Z, I, R, sys, rows, eye
from audit_order import verify
from shrink11 import profile, hnf
from math import prod
from cypari2 import Pari
import json


def data(i):
    G = [Z(64, 64, list(map(I, r))) for r in read(f"integral_system{i}")["forms"]]
    B = [Z(16, 16, list(map(I, r))) for r in read(f"module_actions{i}")["values"]]
    return G, B


def context(i):
    nf, H = verify(i)
    gp = Pari()
    gp.allocatemem(512 * 1024**2, silent=True)
    F, B = data(i)
    J = Z([b.transpose().tolist()[0] for b in B]).transpose()
    U, q = J.inv().numer_denom()
    assert J * U == q * eye(16)
    T = [Z(64, 64, list(map(I, r))) for r in read(f"module_actions{i}")["variables"]]
    return gp, nf, F, T, U


def params(ctx, K):
    gp, nf, F, T, U = ctx
    A = Z(K.tolist()[:3])
    S = Z([r for t in T for r in (t * A.transpose()).transpose().tolist()])
    assert S.rank() == 48
    X = U * Z([(A * g * A.transpose()).entries() for g in F])
    a, b, c, _, d, e, _, _, f = [
        gp.Col(list(map(int, r))) for r in X.transpose().tolist()
    ]

    def mul(x, y):
        return gp.nfeltmul(nf, x, y)

    u = mul(a, d) - mul(b, b)
    v = mul(a, f) - mul(c, c)
    t = mul(a, e) - mul(b, c)
    w = mul(u, v) - mul(t, t)
    assert any(a) and any(u) and any(w)
    return -u, -mul(u, w)


def trim(gp, nf, P, v):
    k = int(gp.nfeltval(nf, v, P))
    p, e = int(P[0]), int(P[2])
    assert k >= 0
    bound = k + 1 + (2 * e if p == 2 else 0)
    q = p ** ((bound + e - 1) // e)
    y = gp.Col([int(t) % q for t in v])
    assert gp.nfeltval(nf, y, P) == k
    return y


def make(gp, nf, P):
    pi = P[1]
    e, f = int(P[2]), int(P[3])
    assert (e, f) == (4, 1) and P[0] == 2

    def val(a):
        return 1000000 if not any(a) else int(gp.nfeltval(nf, a, P))

    assert val(pi) == 1

    def mul(a, b):
        z = gp.nfeltmul(nf, a, b)
        return z if z.type() == "t_COL" else z * one

    def red(a):
        return gp.Col([int(z) % 8 for z in a])

    one = gp.Col([1] + [0] * 15)
    powers = [one]
    for j in range(4):
        powers.append(mul(powers[-1], pi))
    Q = []
    for x in range(32):
        a = sum(powers[j] * ((x >> j) & 1) for j in range(5))
        Q.append(red(mul(a, a)))

    def normalize(a, odd):
        v = val(a)
        assert 0 <= v < 1000000
        b = gp.nfeltdiv(nf, a, gp.nfeltpow(nf, pi, v - ((v - odd) % 2)))
        if b.type() != "t_COL":
            b = b * one
        d = int(gp.denominator(b))
        assert d % 2 == 1
        t = red(b * d * pow(d, -1, 8))
        assert val(t) == (v - odd) % 2
        return t

    def check(x, y):
        for odd in (0, 1):
            A = [normalize(v, odd) for v in (one, -x, -y)]
            for j in range(3):
                if val(A[j]) != 0:
                    continue
                B, C = [[mul(a, t) for t in Q] for h, a in enumerate(A) if h != j]
                for u, b in enumerate(B):
                    for v, c in enumerate(C):
                        if val(A[j] + b + c) >= 9:
                            return [odd, j, u, v]
        return None

    return check


def loadsection(i):
    k = {12: 680, 16: 69}[i]
    y = read(f"section{i}_{k}")
    K = Z([list(map(I, r)) for r in y["K"]])
    p = I(y["p"])
    v = Z(1, 64)
    for j, t in y["v"]:
        v[0, j] = t
    assert v == Z(
        [
            [
                int(j == 5) + int(j == 9) if i == 12 else int(j == 3) - int(j == 0)
                for j in range(64)
            ]
        ]
    )
    return k, K, p, v


def audit(i):
    k, K, p, v = loadsection(i)
    ctx = context(i)
    gp, nf, F, T, U = ctx
    J = Z([(v * t).entries() for t in T])
    assert J.rank() == 16 and K.nrows() == 48 and J * K.transpose() == Z(16, 48)
    assert abs(hnf(K.transpose()).det()) == 1
    G = [K * g * K.transpose() for g in F]
    D = prod(profile(G))
    assert D % p == 0 and D % (p * p) != 0
    print("section", i, k, D.bit_length(), p.bit_length(), flush=True)
    N = D // p
    x, y = params(ctx, K)
    signs = [list(map(int, gp.nfeltsign(nf, u))) for u in (x, y)]
    assert all(a == 1 or b == 1 for a, b in zip(*signs))
    out = []
    for ell in [2, 3, 5, 7, 19, 59, 73, 89, 139, 251, 401, 451947809, 1146714946224949]:
        if N % ell:
            continue
        assert gp.isprime(ell)
        r = 0
        while N % ell == 0:
            N //= ell
            r += 1
        tests = []
        for j, P in enumerate(gp.idealprimedec(nf, ell)):
            if ell == 2 and i == 12:
                w = make(gp, nf, P)(x, y)
                assert w is not None
                tests.append(w)
            elif ell == 2 and i == 16:
                # The parent form is split at each of these primes.
                assert read("cross_system16")[0] == [2, [1, 1, 1, 1]]
                tests.append("split parent")
            else:
                sign = int(gp.nfhilbert(nf, trim(gp, nf, P, x), trim(gp, nf, P, y), P))
                assert sign == 1, (ell, j, sign)
                tests.append(sign)
        print(ell, r, tests, flush=True)
        out.append([ell, r, tests])
    assert N == 1
    save(f"section_local{i}", dict(real=signs, tests=out))
    cert = json.loads(read(f"cert{i}_{k}"))
    assert cert[0][0] == p and gp.primecertisvalid(cert)
    print("prime certified, one residual place by reciprocity", flush=True)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError
    audit(int(sys.argv[1]))
