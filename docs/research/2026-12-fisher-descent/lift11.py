"""Reconstruct the transferred form over the octic field for Fisher 12."""

from trans11 import inputs11, get, solve, model, key, bits, Q, read, flatten, IJ
from quartic11 import save
from cypari2 import Pari
from flint import fmpz
from compact11 import compact


def lifted(b, D, m):
    def red(t):
        return t.numerator * pow(t.denominator, -1, m) % m

    def sqrt(x, y):
        r = fmpz(y)
        for _ in range(18):
            t = (r - (r * r - x) * pow(2 * r, -1, m)) % m
            if t == r:
                return t
            r = t
        raise ValueError

    a = read("dlfour12_1")
    r = sqrt(a["D"], b[1])
    e = sqrt(sum(red(Q(*v)) * w for v, w in zip(a["d"], [1, r])), b[2])
    v = [1, r, e, r * e % m]
    z = sqrt(sum(red(t) * s for t, s in zip(flatten(D), v)), b[4])
    return v + [x * z % m for x in v]


def check(R, U, gam):
    N = type(gam[0])
    F = compact(N, N(1))
    M = type(N().a)
    L = type(M().a)

    def y(z):
        return F(N(M(L(*z[:2]), L(*z[2:4])), M(L(*z[4:6]), L(*z[6:]))))

    g = list(map(F, gam))
    u = list(map(y, R))
    for j in range(8):
        assert sum(
            x * F(pack0(r[j], N)) * (1 + (a != b)) for x, r, (a, b) in zip(u, U, IJ)
        ) == sum(
            g[a] * g[b] * F(pack0(r[j].bar(), N)) * (1 + (a != b))
            for r, (a, b) in zip(U, IJ)
        )
    print("transfer checked", flush=True)
    a, b, c = u[0], u[1], u[4]
    assert a * c != b * b
    for i in [2, 3]:
        for j in range(i, 4):
            assert (a * c - b * b) * u[key(i, j)] == u[i] * (
                c * u[j] - b * u[key(1, j)]
            ) + u[key(1, i)] * (a * u[key(1, j)] - b * u[j])
    print("rank two verified", flush=True)


def pack0(x, N):
    a, b, c, d = flatten(x)
    L = type(N().a.a)
    return N(type(N().a)(L(a, b), L(c, d)))


def run(k):
    p = 647
    m = fmpz(p) ** k
    U, gam, D = inputs11(12)
    B = []
    for v in model(12, p, D):
        b = lifted(v, D, m)
        B.append(b + get(U, gam, b, m, p))
        print("row", len(B), flush=True)
    assert len(B) == 8
    C = solve(B, 8, m, p)
    gp = Pari()
    gp.allocatemem(256 * 1024**2, silent=True)

    def frac(x):
        y = gp.bestappr(gp.Mod(int(x), int(m)))
        a, b = int(y.numerator()), int(y.denominator())
        assert (a - x * b) % m == 0
        return Q(a, b)

    R = [[frac(z) for z in row] for row in zip(*C)]
    print("bits", bits(R), m.bit_length(), flush=True)
    check(R, U, gam)
    save("rank11_12", [[str(x) for x in r] for r in R])


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError
    run(2048)
