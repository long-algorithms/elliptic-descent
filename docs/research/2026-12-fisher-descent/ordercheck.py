"""Audit the coefficient order by multiplication, trace and radical ideal tests."""

from fieldaction import read, I, Z, R, save, rows, eye, sys
from shrink11 import hnf
from flint import nmod_mat as N
from sympy import primerange

from cypari2 import Pari


def ker(G, p):
    A = N([[int(x % p) for x in r] for r in G.tolist()], p)
    K, k = A.nullspace()
    return (
        Z([[int(v) for v in r] for r in K.transpose().tolist()[:k]])
        if k
        else Z(0, G.ncols())
    )


def regular(A):
    T = Z([a.entries() for a in A])
    U = R(T.transpose()) * R(T * T.transpose()).inv()

    def coord(Y):
        V = R(Y) * U
        X, q = V.numer_denom()
        assert q == 1 and X * T == Y
        return X

    coord(Z([eye(16).entries()]))
    assert all(a * b == b * a for j, a in enumerate(A) for b in A[:j])
    return [coord(Z([(a * b).entries() for b in A])) for a in A]


def radical(B, p):
    # B_i multiplies row coordinates by the i-th element.
    q = p
    while q < 16:
        q *= p
    v = []
    for b in B:
        a = N([[int(z % p) for z in r] for r in b.tolist()], p)
        v.append([int(z) for z in (a**q).entries()])
    K = ker(Z(v).transpose(), p)
    H = hnf(Z(K.tolist() + (eye(16) * p).tolist()))
    assert abs(H.det()) == I(p) ** (16 - K.nrows())
    D, d = H.inv().numer_denom()
    rows = []
    for b in B:
        W = H * b * D
        assert not any(t % d for t in W.entries())
        rows.append((W / d).entries())
    Y = ker(Z(rows).transpose(), p)
    return Y


def run(i):
    s = read(f"order_action{i}")
    A = [Z(16, 16, list(map(I, r))) for r in s["values"]]
    D = I(s["disc"])
    B = regular(A)
    assert (
        Z(
            [
                [
                    sum(x * y for x, y in zip(a.entries(), b.transpose().entries()))
                    for b in B
                ]
                for a in B
            ]
        ).det()
        == D
    )
    gp = Pari()
    k = next(j for j, a in enumerate(A) if a.minpoly().degree() == 16)
    f = A[k].minpoly()
    assert [(g.degree(), e) for g, e in f.factor()[1]] == [(16, 1)]
    print(
        "generator",
        k,
        "real",
        gp.polsturm(gp.Polrev(list(map(int, f.coeffs())))),
        "disc bits",
        D.bit_length(),
        flush=True,
    )
    t = abs(D)
    U = R(eye(16))
    primes = []
    for p in primerange(2, 500000):
        if t % p:
            continue
        v = 0
        while t % p == 0:
            t //= p
            v += 1
        primes.append((p, v))
    if t > 1:
        print("remaining", t.bit_length(), str(t)[:145], flush=True)
    for p, v in primes:
        dims = []
        while True:
            K = radical(B, p)
            r = K.nrows()
            if not r:
                break
            dims.append(r)
            assert 2 * sum(dims) <= v
            H = hnf(Z(K.tolist() + (eye(16) * p).tolist())).lll()
            assert abs(H.det()) == I(p) ** (16 - r)
            U = R(H) * U / p
            # Rows of H/p multiply the previous basis. Conjugate all operators.
            J, b = H.inv().numer_denom()
            T = H * Z([a.entries() for a in B])
            X = []
            for row in T.tolist():
                Y = H * Z(16, 16, row) * J
                assert all(not a % (b * p) for a in Y.entries())
                X.append(Y / (b * p))
            B = X
        print(
            "prime",
            p,
            "exponent",
            v,
            "steps",
            dims,
            "left",
            v - 2 * sum(dims),
            flush=True,
        )
    E = Z(
        [
            [
                sum(x * y for x, y in zip(a.entries(), b.transpose().entries()))
                for b in B
            ]
            for a in B
        ]
    ).det()
    assert E == D * U.det() ** 2
    print("new discr bits", E.bit_length(), "gain", 1 / U.det(), flush=True)
    Y, d = U.numer_denom()
    assert (Y * R(eye(16))).det() != 0
    save(
        f"enlarge_order{i}", dict(Y=rows(Y), den=str(d), disc=str(E), remaining=str(t))
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError
    run(int(sys.argv[1]))
