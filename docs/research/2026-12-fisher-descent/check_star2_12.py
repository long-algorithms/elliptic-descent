"""Exact identity for the norm of the octic half-function on two fibres."""

from trace12 import o, T, l, theta, sc, k, d, key, system
from fibre9 import Q, dot, extension, fibre, form, rat, mons
from check_reduce2 import M, q, delta, read, L as ground
from half2_12 import normalize


def first(X, w, v):
    pairs = [form(row, X, 2) for row in zip(*l["transfer"])]
    Y = [
        sum(pairs[key(i, h)] * Q(z) for h, z in enumerate(l["l0"])) / w
        for i in range(4)
    ]
    assert mons(Y, 2) == pairs
    D = extension(type(w), k)
    lam = [D(*map(Q, z)) for z in read("line_12_0")]
    S = [dot([D(*map(Q, z)) for z in col], X + Y) for col in read("pair9_12_0")[0]]
    cols = [sum(a * S[key(i, j)] for i, a in enumerate(lam)) for j in range(4)]
    m = dot(lam, cols)
    n = v * (2 * Q(sc.beta[2])) / w
    assert m.norm() == n * n

    def trace(t):
        return (t.a + (m.a * t.a - k * m.b * t.b) / n) / (m.a + n)

    u = [trace(x) for x in cols] + [trace(D(k * x.b, x.a)) for x in cols]
    assert sum(z.a * x + z.b * y for x, y, z in zip(u[:4], u[4:], lam)) == 1
    return u


def second(b, g):
    eps = M(ground(0, 1))
    return [(a + c) * Q(1, 2) for a, c in zip(b, g)] + [
        (a - c) / (2 * eps) for a, c in zip(b, g)
    ]


def verify(i, coeff, doc):
    X, w, v = fibre(o, T, i)
    _, _, _, bot, c = T
    D0 = w * form(bot[0], X, 1) + form(bot[1], X, 2) + v * rat(c)
    f, U = system(X, w, v, D0)
    K = type(f)
    L = extension(K, K(q.a, q.b))

    def scalar(t):
        return K(t.a, t.b)

    def load(z):
        return L(*[K(*map(Q, a)) for a in z])

    def linear(forms, basis):
        def part(w):
            return sum(
                z.a * w0.a + z.b * w0.b * d for z, w0 in zip(w, basis, strict=True)
            )

        def other(w):
            return sum(z.a * w0.b + z.b * w0.a for z, w0 in zip(w, basis, strict=True))

        return K(part(forms), other(forms))

    def block(row):
        return L(linear([z.a for z in row], U), linear([z.b for z in row], U))

    x = block([z.a for z in coeff])
    y = block([z.b for z in coeff])
    A = x * x - y * y * L(scalar(delta))
    B = first(X, w, v)
    S = dot([load(z) for z in doc["coeff"]], B)
    beta = load(doc["beta"])
    assert A * L(f) == beta * S * S
    assert beta != 0 and S != 0
    print("Exact norm identity on fibre", i, flush=True)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    b, g, t = normalize()
    coeff = second(b, g)
    for i in (0, 1):
        verify(i, coeff, read("star2_12"))
