"""Search in the dual lattice, restrict, and remove the extra odd prime."""

from reduction11 import *
from flint import fmpz_mod_mat as Zm, fmpz_mod_ctx as ctx
from time import monotonic
from itertools import combinations


def absolute(i):
    O = rational(read(f"ob11_{i}"))
    E = basis(i)
    for row in O.tolist():
        u = mv(row, E)
        a = type(u)(1)
        W = []
        for j in range(8):
            W.append(flatten(a))
            a *= u
        if not R(W).det():
            continue
        V = R(W).inv()
        f = gp.Polrev([-int(z) for z in (R([flatten(a)]) * V).entries()] + [1])
        C, d = (O * V).numer_denom()
        G = (
            R(
                Z(
                    [
                        r[::-1]
                        for r in Z([w[::-1] for w in C.tolist()])
                        .hnf()
                        .tolist()[:8][::-1]
                    ]
                )
            )
            / d
        )
        N = gp.nfinit(
            [f, [gp(1)] + [gp.Polrev([gp(str(z)) for z in r]) for r in G.tolist()[1:]]]
        )
        print(f, N[1], flush=True)
        assert not len(gp.nfcertify(N))
        U = R([[Q(str(r.polcoef(j))) for j in range(8)] for r in N.nf_get_zk()]) * R(W)
        return N, U


def prior(i):
    S = rational(read(f"trace11_{i}")["change"])
    for name in ["orderlat", "flip"]:
        S = rational(read(f"{name}11_{i}")["L"]) * S
    return S


def convert(i, S, O):
    C = S.inv().transpose()
    E = basis(i)
    w = mv(C.tolist()[0], E)
    B = R([flatten(mv(row, E) / w) for row in C.tolist()]) * O.inv()
    Y, d = B.numer_denom()
    print("scale", bits(Y), d.bit_length(), flush=True)
    return Y


def qfc(nf, z):
    return gp.nfbasistoalg(nf, gp.Col([int(x) for x in z]))


def proj(nf, C, G, v):
    def phi(a, b):
        return qfc(nf, (Z([[(a * m * b.transpose())[0, 0] for m in G]]) * C).entries())

    I = [Z([r]) for r in ident(32).tolist()[:4]]
    s = phi(v, v)
    b = [phi(v, u) for u in I]
    return [[s * phi(x, y) - a * t for t, y in zip(b, I)] for a, x in zip(b, I)]


def diag(H):
    out = []
    while H and H[0][0]:
        a = H[0][0]
        out.append(a)
        H = [[v - row[0] * w / a for v, w in zip(row[1:], H[0][1:])] for row in H[1:]]
    return out


def setup(i):
    nf, O = absolute(i)
    d = read(f"dual11_{i}")
    S = rational(d["L"]) * prior(i)
    C = convert(i, S, O)
    G = [Z(32, 32, [int(x) for x in r]) for r in d["forms"]]
    Y = [Z(8, 8, [int(x) for x in r]) for r in d["values"]]
    return nf, C, G, Y


def good(nf, H):
    a, b, c = diag(H)
    return [int(gp.nfhilbert(nf, -a * b, -a * c, pr)) for pr in gp.idealprimedec(nf, 2)]


def makecheck(nf):
    prs = gp.idealprimedec(nf, 2)

    def red(z):
        l = gp.nfalgtobasis(nf, z)
        v = gp.denominator(l)
        w = [int(x) % (1 << 100) for x in l * v * v]
        if not any(w):
            return z
        return qfc(nf, w)

    def check(H):
        a, b, c = diag(H)
        x = red(-a * b)
        y = red(-a * c)
        return all(gp.nfhilbert(nf, x, y, pr) == 1 for pr in prs)

    return check


def points():
    for d in [1, 2, 3, 4, 5, 6]:
        for z in combinations(range(32), d):
            for h in range(1 << (d - 1)):
                a = [0] * 32
                for j, k in enumerate(z):
                    a[k] = 1 - 2 * ((h >> j) & 1)
                yield a


def search(i):
    nf, C, G, Y = setup(i)
    check = makecheck(nf)
    t = monotonic()
    k = 0
    for j, row in enumerate(points()):
        v = Z([row])
        z = Z([[(v * b * v.transpose())[0, 0]] for b in G])
        a = abs(int(Z([(m * z).entries() for m in Y]).det()))
        if not a:
            raise ValueError
        p = a // (a & -a)
        if not gp.ispseudoprime(p) or p < 1000000:
            continue
        k += 1
        if k % 5 == 1:
            print("hit", j, k, p.bit_length(), round(monotonic() - t, 2), flush=True)
        H = proj(nf, C, G, v)
        if not check(H):
            continue
        signs = good(nf, H)
        print(j, k, signs, row, flush=True)
        if not all(s == 1 for s in signs):
            continue
        if i == 16:
            E = [gp.nfeltsign(nf, x) for x in diag(H)]
            if any(len(set(col)) == 1 for col in zip(*E)):
                continue
        assert gp.isprime(p)
        save(f"section11_{i}", dict(row=row, q=str(a), p=str(p)))
        return


def restrict(i):
    A, M = small(i)
    doc = read(f"section11_{i}")
    v = Z([doc["row"]])
    p = int(doc["p"])
    T = rational(read(f"dual11_{i}")["T"]).numer_denom()[0]
    w = T.transpose() * v.transpose()
    J = Z([(m * w).entries() for m in M])
    K = Z(mat(J).matkerint().python()).transpose()
    assert K * J.transpose() == Z(24, 8)
    assert K.rank() == 24
    print("K", bits(K), flush=True)
    F = [K * a * K.transpose() for a in A]
    s = prod(profile(F))
    print(
        "restricted",
        s.bit_length(),
        "cofactor",
        gp.factor(s // p, 10**5),
        s % p,
        flush=True,
    )
    print("primal", F[0].det().bit_length(), gcd(*(int(b.det()) for b in F)) // s)
    assert s % p == 0 and gp.isprime(p)
    assert (s // p) & (s // p - 1) == 0
    return F, K, p


def comb(A):
    return Z([r for a in A for r in a.tolist()])


def primeplane(i):
    F, K, p = restrict(i)
    M = small(i)[1]
    V = R(K.transpose()) * R(K * K.transpose()).inv()
    D = []
    for m in M:
        a, d = (R(K * m) * V).numer_denom()
        assert d == 1 and a * K == K * m
        D.append(a)
    C = R([b.entries() for b in F])
    U = C.transpose() * (C * C.transpose()).inv()
    Y = []
    for m in D:
        T = R([(m * a).entries() for a in F])
        a, d = (T * U).numer_denom()
        assert d == 1 and R(a) * C == T
        Y.append(a)
    H = hnf(comb(F))
    W, d = R(H).inv().numer_denom()
    w = Z([next(r for r in W.transpose().tolist() if any(x % p for x in r))])
    assert all(x % p == 0 for x in (comb(F) * w.transpose()).entries())
    j = next(j for j, c in enumerate(w.entries()) if c % p)
    vals = [int(((w * D0)[0, j] * pow(int(w[0, j]), -1, p)) % p) for D0 in D]
    A = comb([a.transpose() - b * ident(8) for a, b in zip(Y, vals)])
    A, r = Zm(A, ctx(p)).rref()
    assert r == 7
    rows = [[int(x) for x in row] for row in A.tolist()[:7]]
    idx = [next(k for k, z in enumerate(row) if z) for row in rows]
    l = next(k for k in range(8) if k not in idx)
    a = [0] * 8
    a[l] = 1
    for j, row in zip(idx, rows):
        a[j] = (-row[l]) % p
    G = lin(a, F)
    assert Zm(G, ctx(p)).rank() == 2
    h = next(j for j in range(24) if G[j, j] % p)
    k = next(j for j in range(24) if (G[h, h] * G[j, j] - G[h, j] ** 2) % p)
    a, b, c = map(int, [G[h, h], G[h, k], G[k, k]])
    r = int(gp.sqrt(gp.Mod((b * b - a * c) % p, p)).lift())
    z = Z([[int((r * G[h, j] + a * G[k, j] - b * G[h, j]) % p) for j in range(24)]])
    s = next(j for j, v in enumerate(z.entries()) if v)
    T = ident(24)
    for j, v in enumerate(z.entries()):
        T[j, s] = -int(v) * pow(int(z[0, s]), -1, p) % p
    T[s, s] = p
    T = T.lll()
    assert abs(T.det()) == p and all(
        v % p == 0 for v in (T * G * T.transpose()).entries()
    )
    L, B = dual(R([(T * f * T.transpose()).entries() for f in F]))
    A = [Z(24, 24, r) for r in B.tolist()]
    assert prod(profile(A)) < 2**30
    print("new", i, bits(T), bits(B), prod(profile(A)), flush=True)
    save(
        f"pplane11_{i}",
        dict(
            T=pack(R(T * K).tolist()),
            L=pack(L.tolist()),
            forms=[[str(x) for x in b.entries()] for b in A],
        ),
    )


def source(i):
    X = R(ident(32))
    L = R(ident(8))
    for a, b in [("orderlat", "U"), ("flip", "X"), ("pplane", "T")]:
        doc = read(f"{a}11_{i}")
        X = rational(doc[b]) * X
        L = rational(doc["L"]) * L
    A = mats(i)
    C = L * R([(X * R(B) * X.transpose()).entries() for B in A])
    F = [Z(24, 24, [int(z) for z in row]) for row in doc["forms"]]
    assert (
        X.rank() == 24
        and L.det() != 0
        and all(c == R(b).entries() for b, c in zip(F, C.tolist()))
    )
    save(f"plane11_{i}", dict(X=pack(X.tolist()), L=pack(L.tolist())))
    print("index", prod(profile(F)), flush=True)
    return X, L, F


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError
    i = int(sys.argv[1])
    search(i)
    primeplane(i)
    source(i)
