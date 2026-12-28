"""Check two restrictions from the quinary D over K to ternaries over Q."""

from math import gcd, lcm, isqrt
from flint import fmpz_mat as Z
from check_plane2 import check, rank
from check_reduce2 import K, Q, d, q, read, inputs, verify


def primitive(R):
    t = lcm(*(int(z.denominator) for row in R for z in row))
    g = gcd(*(int(z * t) for row in R for z in row))
    return Z([[int(z * t) // g for z in row] for row in R]), Q(g, t)


def transfers(D):
    u = K(0, 1)
    G = [[z * h * t for z in row for t in (K(1), u)] for row in D for h in (K(1), u)]
    return [primitive([[getattr(x, n) for x in row] for row in G]) for n in ("a", "b")]


def restriction(D, rows):
    X = Z(rows)
    assert X.nrows() == 10 and X.ncols() == 3
    (A, a), (F, b) = transfers(D)
    assert X.transpose() * F * X == Z(3, 3)
    H = X.transpose() * A * X
    assert H.det() != 0
    cols = [
        [K(row[i], row[i + 1]) for i in range(0, 10, 2)]
        for row in X.transpose().tolist()
    ]
    assert rank(cols) == 3
    for i, x in enumerate(cols):
        for j, y in enumerate(cols):
            h = sum(x[r] * D[r][s] * y[s] for r in range(5) for s in range(5))
            assert h == K(a * H[i, j])
    return H, cols


def valuation(x, p):
    assert x
    e = 0
    while x % p == 0:
        e += 1
        x //= p
    return e, x


def leg(x, p):
    assert x % p
    if p == 2:
        return 1
    return 1 if pow(x, (p - 1) // 2, p) == 1 else -1


def hilbert(x, y, p):
    i, u = valuation(x, p)
    j, v = valuation(y, p)
    if p == 2:
        k = (
            ((u - 1) // 2) * ((v - 1) // 2)
            + i * ((v * v - 1) // 8)
            + j * ((u * u - 1) // 8)
        )
        return (-1) ** (k % 2)
    return (-1) ** (((p - 1) // 2 * i * j) % 2) * leg(u, p) ** j * leg(v, p) ** i


def primes():
    return [
        2,
        3,
        5,
        7,
        13,
        19,
        43,
        73,
        137,
        173,
        251,
        401,
        2383,
        4019,
        24799,
        86287,
        203659,
        6656483,
        7884004440166457,
        206253114990847763081202284111243297675789,
    ]


def diag(H):
    n, m, z = int(H[0, 0]), int(H[0, 0] * H[1, 1] - H[0, 1] * H[1, 0]), int(H.det())
    assert n * m * z
    return n, n * m, m * z


def local(H):
    a, b, c = diag(H)
    assert sum(x > 0 for x in (a, b, c)) == 2
    det = abs(int(H.det()))
    bad = []
    for p in primes():
        if hilbert(-a * b, -a * c, p) == -1:
            bad.append(p)
        det = valuation(det, p)[1]
    return bad, det


def run():
    _, B = verify(*inputs())
    S, D = check(B, read("plane2_12"))
    for t in (59, 103):
        H, U = restriction(D, read(f"ternary12_{t}"))
        places, n = local(H)
        assert places == ([43, 2383] if t == 59 else [86287])
        assert n.bit_length() == (12390 if t == 59 else 12285)
        print(
            t,
            "anisotropic among tested places",
            places,
            "remaining determinant bits",
            n.bit_length(),
        )
    # One unramified component of L above 2383 has degree one.
    assert all(p % j for p in (2383, 86287) for j in range(2, isqrt(p) + 1))
    assert (1964**2 - d) % 2383 == 0
    v = q.a + 1964 * q.b
    assert leg(int(v.numerator * v.denominator), 2383) == 1
    assert leg(d, 86287) == -1


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    run()
