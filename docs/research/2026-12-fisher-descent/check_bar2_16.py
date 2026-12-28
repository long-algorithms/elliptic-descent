"""Exact final section identities over two disjoint fibres."""

from check_star2_16 import first, second
from trace16 import o, l, T, sc, key, r as lift7, system, alpha
from fibre9 import Q, dot, extension, fibre, form, rat, mons
from half2_16 import normalize
from reduce_comp16 import q, delta, read
from descend2_16 import multipliers


def model_one(X, w, v):
    p = [form(row, X, 2) for row in zip(*l["transfer"])]
    Y = [sum(p[key(i, j)] * Q(a) for j, a in enumerate(l["l0"])) / w for i in range(4)]
    assert mons(Y, 2) == p
    j = sc.j
    D = extension(type(w), j)
    lam = [D(*map(Q, t)) for t in read("line_16_1")]
    cols = [dot([D(*map(Q, z)) for z in row], Y + X) for row in read("pair9_16_1")[0]]
    C = [sum(a * cols[key(i, h)] for i, a in enumerate(lam)) for h in range(4)]
    m = dot(lam, C)
    n = (
        (form(lift7["A"], X, 4) + w * form(lift7["B"], X, 3))
        * (2 * Q(lift7["mu"][2]))
        / (v * w)
    )
    assert n * n == m.norm()

    def trace(t):
        return (t.a + (m.a * t.a - j * m.b * t.b) / n) / (m.a + n)

    B = [trace(x) for x in C] + [trace(D(j * x.b, x.a)) for x in C]
    assert sum(z.a * x + z.b * y for x, y, z in zip(B[:4], B[4:], lam)) == 1
    return B


def check(i, coef, doc):
    X, w, v = fibre(o, T, i)
    _, _, top, bot, c = T
    D0 = w * form(bot[0], X, 1) + form(bot[1], X, 2) + v * rat(c)
    D1 = (
        w * form(top[0], X, 1)
        + form(top[1], X, 2)
        + (w * form(top[2], X, 3) + form(top[3], X, 4)) / v
    )
    u2 = D1 / (D0 * lift7["scale"])
    f, U = system(X, w, v, D0)
    K = type(f)
    L = extension(K, K(q.a, q.b))
    B = first(X, w, v)
    C = model_one(X, w, v)
    S = dot([L(*[K(*map(Q, t)) for t in z]) for z in read("star2_16")["coeff"]], B)
    NS = S.norm()
    d = K(delta.a, delta.b)

    def at(row):
        return sum(
            L(K(z.a.a, z.a.b), K(z.b.a, z.b.b)) * t for z, t in zip(row, U, strict=True)
        )

    for scale, row in coef:
        x = at([z.a for z in row])
        y = at([z.b for z in row])
        E = d * y.norm()
        V = x.norm()
        data = doc[str(scale)]
        a = K(*map(Q, data["beta"]))
        J = dot([K(*map(Q, z)) for z in data["coeff"]], C)
        assert a != 0 and J != 0
        assert (V + E) * f + NS * alpha(scale) / 2 == a * J * J * u2
        print("Last section identity", i, scale, flush=True)


def run(coeff):
    data = read("bar2_16")
    rows = [(scale, [mu * x for x in coeff]) for scale, mu in multipliers()]
    for i in (0, 1):
        check(i, rows, data)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    b, g, _ = normalize()
    run(second(b, g))
