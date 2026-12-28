"""Search for prime residual index among field hyperplanes of a quaternary system."""

from fieldaction import read, save, Z, I, R, sys, rows, eye
from itertools import combinations
from time import monotonic

from cypari2 import Pari

from section64 import data, profile, prod


def vectors():
    for n in range(1, 6):
        for J in combinations(range(64), n):
            for b in range(1 << (n - 1)):
                yield [(j, 1 - 2 * ((b >> k) & 1)) for k, j in enumerate(J)]


def prepare(i):
    F, B = data(i)
    H, d = F[0].inv().numer_denom()
    assert F[0] * H == d * eye(64)
    T = Z([(H * g * H).entries() for g in F])

    def orbit(v):
        return Z([(b * v).entries() for b in B]).transpose()

    Y = orbit(Z([[t[0]] for t in T.tolist()]))
    X = R(Y).inv() * R(T)
    A, q = X.numer_denom()
    print("rat", max(x.bit_length() for x in A.entries()), q.bit_length(), flush=True)
    G = [Z(64, 64, r) for r in A.tolist()]
    L = [R(Y).inv() * R(b) * R(Y) for b in B]
    assert all(g.numer_denom()[1] == 1 for g in L)
    return G, [g.numer_denom()[0] for g in L], Y, q


from shrink11 import hnf
from block_reduce11 import load
from itertools import islice


def init(i):
    F, B, Y, q = prepare(i)
    Z0 = Z([g.entries() for g in F])
    t = monotonic()
    H = eye(16) * q
    for k in [1, 2, 3, 4, 5, 6, 8, 10]:
        v = Z([[g[k, k]] for g in F])
        H = hnf(Z(H.tolist() + [(a * v).entries() for a in B]))
        print("hermite", k, H.det().bit_length(), monotonic() - t, flush=True)
    H = H.lll().transpose()
    print("reduced", monotonic() - t, flush=True)
    L = R(H).inv()
    X, n = (L * R(Z0)).numer_denom()
    print(
        "new",
        max(x.bit_length() for x in X.entries()),
        n.bit_length(),
        monotonic() - t,
        flush=True,
    )
    U = [L * R(b) * R(H) for b in B]
    assert all(a.numer_denom()[1] == 1 for a in U)
    save(
        f"sdata{i}",
        dict(G=rows(X), B=rows(Z([a.numer_denom()[0].entries() for a in U]))),
    )


def sample(i, limit=20000):
    t = monotonic()
    gp = Pari()
    d = read(f"sdata{i}")
    G = [Z(64, 64, r) for r in load(d["G"]).tolist()]
    B = load(d["B"])
    A = Z(256, 16, B.entries())
    a = 0
    hits = []
    for k, v in enumerate(islice(vectors(), limit)):
        z = Z([[sum(r * s * F[j, l] for j, r in v for l, s in v)] for F in G])
        D = abs(Z(16, 16, (A * z).entries()).det())
        assert D
        h = D.gcd(a)
        if h != a:
            a = h
            print("gcd", k, a.bit_length(), str(a)[:50], flush=True)
        if k < 2:
            continue
        p = D // a
        for ell in [2, 3, 5, 7]:
            while not p % ell:
                p //= ell
        if p > 1000 and gp.ispseudoprime(int(p)):
            print(
                "hit",
                k,
                v,
                p.bit_length(),
                str(D // (a * p)),
                monotonic() - t,
                flush=True,
            )
            hits.append([v, str(p), str(D // (a * p))])
            save(f"hit{i}_{k}", hits[-1])
        if k % 2000 == 0:
            print("tested", k, monotonic() - t, flush=True)
    save(f"sectionhits{i}", hits)


def raw(i, v):
    s = read(f"module_actions{i}")
    T = [Z(64, 64, list(map(I, r))) for r in s["variables"]]
    w = Z(1, 64)
    for j, b in v:
        w[0, j] = b
    return Z([(w * t).entries() for t in T])


def basis(J):
    gp = Pari()
    gp.allocatemem(512 * 1024**2, silent=True)
    M = gp.matrix(16, 64, list(map(int, J.entries())))
    K = Z(M.matkerint().python()).transpose()
    assert K.nrows() == 48 and not any((K * J.transpose()).entries())
    assert abs(hnf(K.transpose()).det()) == 1
    return K


def run(i, k):
    t = monotonic()
    v, p, _ = read(f"hit{i}_{k}")
    p = I(p)
    J = raw(i, v)
    print("enter", i, k, max(x.bit_length() for x in J.entries()), flush=True)
    K = basis(J)
    print(
        "kernel", max(x.bit_length() for x in K.entries()), monotonic() - t, flush=True
    )
    F, B = data(i)
    G = [K * f * K.transpose() for f in F]
    D = prod(profile(G))
    print("restricted", D.bit_length(), D % p == 0, monotonic() - t, flush=True)
    for a in [
        2,
        3,
        5,
        7,
        11,
        13,
        17,
        19,
        23,
        29,
        43,
        59,
        61,
        73,
        89,
        139,
        251,
        401,
        2069,
        5981,
        203659,
        451947809,
        1146714946224949,
        p,
    ]:
        j = 0
        while D and not D % a:
            j += 1
            D //= a
        if j:
            print(a if a < 10**18 else "P", j, flush=True)
    print("left", D.bit_length(), str(D)[:80], flush=True)
    save(f"section{i}_{k}", dict(v=v, p=str(p), K=rows(K)))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError
    i = int(sys.argv[1])
    init(i)
    sample(i)
    run(i, {12: 680, 16: 69}[i])
