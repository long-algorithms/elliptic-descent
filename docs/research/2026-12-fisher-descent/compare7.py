"""Solve for the mixed product on the two companion presentations."""

from audit_octic import Q, t, x, form, mons, json, projector, cons


def lin(d, k):
    return form(
        [Q(*z[0]) + t * Q(*z[1]) for z in d[k]],
        mons(1 if k in ["L", "Z", "plane"] else 2),
    )


def norm(y, d):
    return (y * y.compose(*x, -t) % (t * t - d)).subs({"t": 0})


def bracket(y, z, d):
    return norm(y + z, d) - norm(y, d) - norm(z, d)


def nd(o):
    a, b = (Q(*r) for r in o["d"])
    return a * a - b * b * o["D"]


def arrays(o, l):
    W = form(o["f"], mons(2)) / o["m"]
    d, e = o["D"], l["D"]
    L, R, Z = map(lambda k: lin(o, k), ("L", "cross", "Z"))
    H, X, V = map(lambda k: lin(l, k), ("H", "plane", "V"))
    P0 = norm(R, d) + W * norm(L, d)
    P1 = bracket(R, L, d)
    U0 = norm(H, e) + W * norm(X, e)
    U1 = bracket(H, X, e)
    T0 = P0 * U0 + W * P1 * U1
    T1 = P0 * U1 + P1 * U0
    N = W * norm(Z, d) * norm(V, e) * (nd(o) * nd(l)).sqrt()
    return W, P0, P1, H, X, T0, T1, N


def ker(M):
    A, n = M.rref()
    pivs = [next(j for j in range(A.ncols()) if A[i, j]) for i in range(n)]
    others = [j for j in range(A.ncols()) if j not in pivs]
    return [
        [
            int(i == j) if i not in pivs else -A[pivs.index(i), j]
            for i in range(M.ncols())
        ]
        for j in others
    ]


def inter(o, l):
    pr = projector(o)
    W, P0, P1, H, X, T0, T1, N = arrays(o, l)

    def bs(k):
        A, r = pr(mons(k), k).rref()
        return [mons(k)[next(j for j in range(A.ncols()) if A[i, j])] for i in range(r)]

    a, b = [W * x for x in bs(2)], bs(3)
    print("basis", len(a), len(b), flush=True)
    for s in (1, -1):
        # T1 A=(T0+sN)B
        M = pr([y * T1 for y in a] + [-y * (T0 + s * N) for y in b], 11)
        V = ker(M)
        print("kernel", s, len(V), flush=True)
        if len(V) != 1:
            continue
        v = V[0]
        A = form(v[:8], a)
        B = form(v[8:], b)
        R = pr([T0, A * A + W * B * B], 8)
        if R.rank() != 1:
            continue
        i = next(i for i in range(R.nrows()) if R[i, 1])
        c = R[i, 0] / R[i, 1]
        if any(pr([T1 - 2 * c * A * B], 7).entries()):
            continue
        co = cons(o)[2] * 10230
        h = c / Q(co.numerator, co.denominator)

        def coeff(y, k):
            z = y.to_dict()
            return [str(z.get(next(iter(v.to_dict())), 0)) for v in mons(k)]

        return dict(A=coeff(A, 4), B=coeff(B, 3), h=str(h))
    raise ValueError("No mixed product was found")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions are required")
    from scale7 import normscale

    o, l, r = [json.load(open(n)) for n in ("cover8.json", "comp7.json", "lift7.json")]
    out = inter(o, l)
    assert all(out[k] == r[k] for k in out)
    assert [str(a) for a in normscale(r["h"])] == r["mu"]
    print("Recovered the mixed product and norm solution")
