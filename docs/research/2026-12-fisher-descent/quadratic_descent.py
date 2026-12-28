"""Exact upper bounds on rank for y^2=x(x^2+A*x+B) with one rational point of order two.

The arithmetic engine is PARI. There is no number-field class-group step.
"""

from functools import lru_cache
from math import gcd, isqrt, prod

try:
    from cypari import pari
except ModuleNotFoundError as exc:
    if exc.name != "cypari":
        raise
    from cypari2 import Pari

    pari = Pari()


@lru_cache(maxsize=20000)
def factors(x):
    ans = {int(q): int(e) for q, e in pari.factor(abs(x)).python()}
    assert prod(q**e for q, e in ans.items()) == abs(x)
    assert all(pari.isprime(q) for q in ans)
    return ans


def sf(x):
    return (-1 if x < 0 else 1) * prod(q for q, e in factors(x).items() if e % 2)


def relations(columns):
    # Dependencies among binary column vectors as bit masks.
    piv = {}
    for i, v in enumerate(columns):
        m = 1 << i
        while v:
            k = v.bit_length()
            if k not in piv:
                piv[k] = (v, m)
                break
            w, u = piv[k]
            v ^= w
            m ^= u
        else:
            yield m


def spanrank(columns):
    return len(columns) - len(list(relations(columns)))


def combine(xs, m):
    return prod(x for j, x in enumerate(xs) if m >> j & 1)


def val(a, p):
    if not a:
        return 10**6
    j = 0
    while a % p == 0:
        a //= p
        j += 1
    return j


def label(x, p):
    # Rational local squareclass. Place zero denotes the real place.
    assert x
    if not p:
        return int(x < 0)
    e = val(x, p)
    u = x // (p**e)
    if p == 2:
        return (e & 1) | ((u % 8) - 1)
    return (e & 1) | (2 if pow(u, (p - 1) // 2, p) != 1 else 0)


def norm(g, D):
    a, b = g
    return a * a - D * b * b


def multiply(g, h, D):
    a, b = g
    c, d = h
    u, v = a * c + D * b * d, b * c + a * d
    z = isqrt(gcd(u, v))
    if z > 1 and u % (z * z) == 0 and v % (z * z) == 0:
        return (u // (z * z), v // (z * z))
    return u, v


def scalar(g, D, p):
    # Returns q modulo squares and D, where g=q times a local square.
    a, b = g
    if not b:
        return label(a, p)
    n = norm(g, D)
    if not p:
        return int(a < 0) if D > 0 else 0
    e = val(n, p) // 2
    u = n // (p ** (2 * e))
    j = min(val(a, p), e)
    if p == 2:
        r = next(t for t in range(1, 32, 2) if (t * t - u) % 32 == 0)
        # Both signs give the same class modulo D. Take the smaller valuation.
        w = max([a + r * (2**e), a - r * (2**e)], key=lambda z: -val(z, 2))
        assert val(w, 2) <= j + 1
    else:
        if val(a, p) < e:
            return label(2 * a, p)
        r = int(pari(f"lift(sqrt(Mod({u % p},{p})))"))
        w = a + r * p**e
        if val(w, p) > j:
            w = a - r * p**e
        assert val(w, p) == j
    return label(2 * w, p)


class Local:
    """Linear coordinates via the norm and its rational kernel."""

    def __init__(self, D, p):
        self.D, self.p = D, p
        self.base = {}
        self.d = label(D, p)
        self.target = (1 if D > 0 else 0) if p == 0 else (1 + (self.d == 0) + (p == 2))

    def code(self, g):
        n = label(norm(g, self.D), self.p)
        v = n
        while v:
            k = v.bit_length()
            if k not in self.base:
                self.base[k] = v, g
                return n
            w, h = self.base[k]
            g = multiply(g, h, self.D)
            v ^= w
        a = scalar(g, self.D, self.p)
        if self.d and a & (1 << (self.d.bit_length() - 1)):
            a ^= self.d
        return n | (a << 3)


def probes(A, B, C, p):
    # Gamma = 4*(x-theta) with x=z/2, theta=(-A+sqrt(C))/2.
    yield 0
    if not p:
        # For C>0 take x between the smallest two real roots, if necessary.
        if B > 0 and A > 0:
            yield -A
        return
    vmax = max(val(B, p), val(C, p)) + 5
    ulist = [i for i in range(1, 28) if i % p]
    ulist += [-i for i in ulist]
    if p > 29:
        ulist += [((i * 104729 + 37) ** 3) % p for i in range(1, 36)]
    starts = [0, -A]
    if label(C, p) == 0:
        e = val(C, p) // 2
        h = vmax + 6
        c = C // (p ** (2 * e))
        if p == 2:
            t = 1
            for i in range(3, h):
                if ((t * t - c) >> i) & 1:
                    t += 1 << (i - 1)
        else:
            t = int(pari(f"lift(sqrt(Mod({c % p},{p})))"))
            for i in range(1, h):
                t += ((c - t * t) // (p**i) * pow(2 * t, -1, p) % p) * p**i
        assert (t * t - c) % p**h == 0
        starts += [-A + t * p**e, -A - t * p**e]
    for us in (ulist[:5], ulist[5:]):
        for k in range(vmax + 1):
            pk = p**k
            for a in starts:
                for u in us:
                    z = a + pk * u
                    if z and not label(2 * z * ((z + A) ** 2 - C), p):
                        yield z


def local_basis(A, B, C, D, s, L):
    basis = []
    seen = set()
    if not L.target:
        return basis
    for z in probes(A, B, C, L.p):
        if z in seen:
            continue
        seen.add(z)
        if z:
            assert label(2 * z * ((z + A) ** 2 - C), L.p) == 0
        v = L.code((2 * (z + A), -2 * s))
        if spanrank(basis + [v]) > len(basis):
            basis.append(v)
            if len(basis) == L.target:
                return basis
    raise RuntimeError(("local spanning failed", A, B, L.p, basis, L.target))


def generators(A, B, C, D, S):
    # Norm of gamma lies in the squareclasses supported at primes of B.
    ds = [-1] + list(factors(B))
    cols = [
        sum((int(pari.hilbert(d, D, p)) < 0) << j for j, p in enumerate([0] + S))
        for d in ds
    ]
    gs = []
    for w in relations(cols):
        d = combine(ds, w)
        X, Y, Z = map(int, pari(f"qfsolve(matdiagonal([1,{-D},{-d}]))"))
        assert Z and X * X - D * Y * Y == d * Z * Z and gcd(X, Y, Z) == 1
        gs.append((X, Y))
    omit = -1 if D < 0 else next(iter(factors(D)))
    gs.extend((q, 0) for q in [-1] + S if q != omit)
    return gs


def bound(A, B, verbose=False):
    C = A * A - 4 * B
    assert B and C
    D = sf(C)
    assert D != 1
    s = isqrt(C // D)
    assert D * s * s == C
    S = sorted({2, *factors(C), *factors(B)})
    gs = generators(A, B, C, D, S)
    n = len(gs)
    rows = []
    for p in [0] + S:
        L = Local(D, p)
        base = local_basis(A, B, C, D, s, L)
        cols = [L.code(g) for g in gs]
        for w in relations(
            [sum(((c >> k) & 1) << j for j, c in enumerate(base)) for k in range(6)]
        ):
            row = sum(((c & w).bit_count() % 2) << j for j, c in enumerate(cols))
            if row:
                rows.append(row)
        if verbose:
            print(p, base, n - spanrank(rows))
    return n - spanrank(rows) - 1  # rational 2-torsion has dimension one


def model(coefs):
    # For Dujella's models y^2+xy=x^3+a4*x+a6.
    assert coefs[:3] == [1, 0, 0]
    u, v = coefs[3:]
    rr = pari(f"select(t->poldegree(t)==1,factor(x^3+x^2+{16 * u}*x+{64 * v})[,1])")
    assert len(rr) == 1
    r = -int(rr[0].polcoef(0))
    assert r**3 + r * r + 16 * u * r + 64 * v == 0
    return 3 * r + 1, 3 * r * r + 2 * r + 16 * u
