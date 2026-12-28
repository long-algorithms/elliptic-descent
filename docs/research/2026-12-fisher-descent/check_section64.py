"""Second local proof on the changed ternary lattices. No large prime certificate needed."""

from section64 import (
    data,
    loadsection,
    read,
    save,
    I,
    Z,
    R,
    eye,
    rows,
    profile,
    prod,
    Pari,
    sys,
    verify,
    trim,
)
from block_reduce11 import load


def dyadic(gp, nf, P, xy):
    e, f = int(P[2]), int(P[3])
    assert (e, f) in [(4, 1), (2, 2)]
    pi = P[1]

    def val(x):
        return int(gp.nfeltval(nf, x, P)) if any(x) else 10000

    assert val(pi) == 1
    one = gp.Col([1] + [0] * 15)

    def vec(z):
        return z if z.type() == "t_COL" else one * z

    def mul(x, y):
        return vec(gp.nfeltmul(nf, x, y))

    digits = [0 * one, one]
    if f == 2:
        u = next(
            gp.Col(r)
            for r in eye(16).tolist()
            if val(gp.Col(r)) == val(gp.Col(r) + one) == 0
        )
        digits += [u, u + one]
    reps = [0 * one]
    for _ in range(e + 1):
        reps = [mul(r, pi) + a for r in reps for a in digits]
    H = Z(gp.idealpow(nf, P, 2 * e + 1).python())
    U, d = H.inv().numer_denom()
    assert abs(H.det()) == 2 ** (f * (2 * e + 1)) and 8 % d == 0

    def key(v):
        return tuple(int(x % d) for x in (U * Z(16, 1, list(map(int, v)))).entries())

    def norm(a, t):
        k = val(a)
        assert 0 <= k < 10000
        y = vec(gp.nfeltdiv(nf, a, gp.nfeltpow(nf, pi, k - ((k - t) % 2))))
        m = int(gp.denominator(y))
        assert m % 2 == 1
        z = gp.Col([int(v) % 8 for v in y * m * pow(m, -1, 8)])
        assert val(z) == (k - t) % 2
        return z

    for t in range(2):
        A = [norm(a, t) for a in (one, -xy[0], -xy[1])]
        for j in range(3):
            if val(A[j]):
                continue
            b, c = [a for l, a in enumerate(A) if l != j]
            L = {key(mul(b, mul(x, x))): u for u, x in enumerate(reps)}
            for v, y in enumerate(reps):
                z = -A[j] - mul(c, mul(y, y))
                u = L.get(key(z))
                if u is not None:
                    x = reps[u]
                    assert val(z - mul(b, mul(x, x))) >= 2 * e + 1
                    return [t, j, u, v]
    raise ArithmeticError("No dyadic lift")


def recover(i):
    _, K, p, v = loadsection(i)
    if "--archive" in sys.argv:
        d = read(f"section_map{i}")
        d["forms"] = []
        for k in range(4):
            for a in read(f"ternary_{i}_{k}"):
                assert len(a) == 1176
                x = iter(a)
                g = Z(48, 48)
                for j in range(48):
                    for l in range(j, 48):
                        g[j, l] = g[l, j] = next(x)
                d["forms"].append(g.entries())
    else:
        d = read(f"shortsection{i}")
    H, Q = map(load, [d["rows"], d["change"]])
    G = [Z(48, 48, list(map(I, r))) for r in d["forms"]]
    T = [Z(64, 64, list(map(I, r))) for r in read(f"module_actions{i}")["variables"]]
    F, B = data(i)
    assert len(G) == 16 and all(
        g == g.transpose() and all(g[j, j] % 2 == 0 for j in range(48)) for g in G
    )
    assert H.rank() == 48 and abs(Q.det()) == p
    J0 = Z([(v * t).entries() for t in T])
    assert J0.rank() == 16 and not any((J0 * H.transpose()).entries())
    if "--export" in sys.argv:
        save(f"section_map{i}", dict(rows=rows(H), change=rows(Q)))
        for k in range(4):
            save(
                f"ternary_{i}_{k}",
                [
                    [int(g[j, l]) for j in range(48) for l in range(j, 48)]
                    for g in G[4 * k : 4 * k + 4]
                ],
            )
    assert Q * Z([g.entries() for g in G]) == Z(
        [(H * g * H.transpose()).entries() for g in F]
    )
    V = R(H).transpose() * R(H * H.transpose()).inv()
    M = []
    C = []
    L = R(Q).inv()
    for t, b in zip(T, B, strict=True):
        s, q = (R(H * t.transpose()) * V).numer_denom()
        assert q == 1 and s * H == H * t.transpose()
        c, q = (L * R(b) * R(Q)).numer_denom()
        assert q == 1 and Q * c == b * Q
        assert c * Z([g.entries() for g in G]) == Z([(s * g).entries() for g in G])
        M.append(s.transpose())
        C.append(c)
    return G, M, C


def direct(i):
    G, M, C = recover(i)
    D = prod(profile(G))
    print("polar", D.bit_length(), flush=True)
    J = Z([c.transpose().tolist()[-1] for c in C]).transpose()
    S = Z([r for m in M for r in m.transpose().tolist()[-3:]])
    assert S.det() and J.det()
    E = Z([[g[j, k] for j in range(45, 48) for k in range(j, 48)] for g in G])
    V, q = (R(J).inv() * R(E)).numer_denom()
    assert J * V == E * q
    nf, _ = verify(i)
    gp = Pari()
    gp.allocatemem(512 * 1024**2, silent=True)
    a, b, c, d, e, f = [gp.Col(list(map(int, r))) for r in V.transpose().tolist()]

    def mul(x, y):
        return gp.nfeltmul(nf, x, y)

    u = mul(a, d) - mul(b, b)
    det = mul(u, f) - mul(a, mul(e, e)) - mul(d, mul(c, c)) + 2 * mul(b, mul(c, e))
    assert all(any(x) for x in (a, u, det))
    xy = [-u, -mul(mul(a, u), det)]
    signs = [list(map(int, gp.nfeltsign(nf, u))) for u in xy]
    assert all(x == 1 or y == 1 for x, y in zip(*signs))
    places = []
    for p in [2, 3, 5, 7, 19, 59, 73, 89, 139, 251, 401, 451947809, 1146714946224949]:
        if D % p:
            continue
        assert gp.isprime(p)
        while D % p == 0:
            D //= p
        tests = []
        for P in gp.idealprimedec(nf, p):
            if p == 2:
                tests.append(dyadic(gp, nf, P, xy))
            else:
                x, y = [trim(gp, nf, P, z) for z in xy]
                h = int(gp.nfhilbert(nf, x, y, P))
                assert h == 1
                tests.append(h)
        print("prime", p, tests, flush=True)
        places.append([p, tests])
    assert D == 1
    save(f"direct_section{i}", dict(signs=signs, places=places))
    save(
        f"section_actions{i}",
        dict(
            variables=rows(Z([m.entries() for m in M])),
            values=rows(Z([c.entries() for c in C])),
        ),
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError
    direct(int(sys.argv[1]))
