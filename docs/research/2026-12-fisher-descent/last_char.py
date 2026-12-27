"""Recover and verify the rational squareclass in the seventh pairing.

The norm index bounds the support, with denominator valuations included.
Local samples use smooth points with w and v nonzero at good odd primes.
The support and residues are rechecked when verifying a supplied proof.
"""

from fractions import Fraction as R
from math import lcm, prod
from pathlib import Path

from flint import nmod_mat
from sympy import factorint, isprime, primerange

from check_four import hilbert, indices, square, supported
from check_seven import SIXTH, get
from last_geometry import companion, rows
from residue import base, roots


def discriminant(e):
    n = e["A"] ** 2 - 4 * e["B"]
    assert n
    d = 1 if n > 0 else -1
    for p in e["S"][1:]:
        while n % p == 0:
            n //= p
            d = d * p if d % p else d // p
    assert abs(n) == 1 and d != 1
    return d


def extra_primes(index, S, hints=None):
    # Outside S the h valuation is the ideal norm valuation modulo two.
    # Only odd exponents matter, even for negative valuations.
    n = index.numerator * index.denominator
    for p in S:
        while n % p == 0:
            n //= p
    if hints is None:
        hints = []
        if not square(n):
            for p, e in factorint(n, limit=100000).items():
                if e % 2 and not square(p):
                    if isprime(p):
                        hints.append(int(p))
                    else:
                        from cypari import pari

                        hints.extend(
                            int(q) for q, k in pari.factor(int(p)).python() if k % 2
                        )
    assert len(set(hints)) == len(hints)
    for p in hints:
        assert p > 2 and p not in S and n % p == 0
        if p < 2**64:
            assert isprime(p)
        else:
            from cypari import pari

            assert pari.isprime(p)
        n //= p
    assert square(n)
    return sorted(hints)


def character(p, basis):
    return [int(pow(a, (p - 1) // 2, p) == p - 1) for a in basis]


class Sampler:
    def __init__(self, o, T, b):
        self.o = o
        ev, od, top, bot, C = T
        self.ab = rows(b)
        self.T = T
        self.den = lcm(
            o["m"],
            *(
                a.denominator
                for q in [ev, od, *top, *bot, [C], *self.ab[0], *self.ab[1]]
                for a in q
            ),
        )

    def setup(self, p):
        assert self.den % p

        def red(a):
            return a.numerator * pow(a.denominator, -1, p) % p

        ev, od, top, bot, C = self.T
        self.p = p
        self.m = pow(self.o["m"], -1, p)
        self.ev = [red(a) for a in ev]
        self.od = [red(a) for a in od]
        self.coeffs = [
            [[red(a) for a in q] for q in row] for row in [*self.ab, top, bot]
        ]
        self.C = red(C)

    def coord(self, x):
        p = self.p
        self.z = [[prod(x[i] for i in I) % p for I in indices[j]] for j in range(1, 5)]

        def ev(a, n):
            return sum(t * c for t, c in zip(a, self.z[n - 1], strict=True)) % p

        assert any(a % p for a in x) and not any(ev(self.o[q], 2) for q in ["F", "G"])
        self.w2 = ev(self.o["f"], 2) * self.m % p
        self.E, self.O = ev(self.ev, 4), ev(self.od, 3)
        self.parts = [[ev(a, j) for j, a in enumerate(row, 1)] for row in self.coeffs]

    def evaluate(self, w, v, K):
        p = self.p
        assert (
            w % p
            and v % p
            and (w * w - self.w2) % p == 0
            and (v * v - self.E - w * self.O) % p == 0
        )

        def piece(a, b, c, d):
            return ((w * a + b) * v + w * c + d) % p

        A, B, D1 = (piece(*s) for s in self.parts[:3])
        j, k = self.parts[-1]
        D0 = (w * j + k + self.C * v) * v
        return ((A * A - K * B * B) * D1 * D0) % p

    def sample(self, p, K):
        self.setup(p)
        rt = roots(p)
        for x in base(self.o["F"], self.o["G"], p):
            self.coord(x)
            a = rt[self.w2]
            if a <= 0:
                continue
            for w in (a, p - a):
                b = rt[(self.E + w * self.O) % p]
                if b <= 0:
                    continue
                for v in (b, p - b):
                    z = self.evaluate(w, v, K)
                    if z:
                        return [x, w, v, z]


def samples(o, T, b, K, basis):
    sampler = Sampler(o, T, b)
    chars = {}
    A = []
    for p in primerange(3, 10000):
        if p in basis or not sampler.den % p or not o["F"][9] % p:
            continue
        line = character(p, basis)
        if nmod_mat(A + [line], 2).rank() == len(A):
            continue
        val = sampler.sample(p, K)
        if val:
            A.append(line)
            chars[str(p)] = val
            if len(A) == len(basis):
                y = nmod_mat(
                    [
                        [int(pow(r[-1], (int(q) - 1) // 2, int(q)) == int(q) - 1)]
                        for q, r in chars.items()
                    ],
                    2,
                )
                sol = nmod_mat(A, 2).inv() * y
                return chars, prod(a for j, a in enumerate(basis) if sol[j, 0])
    raise ArithmeticError("Insufficient independent characters")


def certify(o, T, b, K, basis, chars, h):
    assert h and h == (-1 if h < 0 else 1) * prod(p for p in basis[1:] if h % p == 0)
    sampler = Sampler(o, T, b)
    A = []
    for name, (x, w, v, z) in chars.items():
        p = int(name)
        assert 2 < p < 2**64 and isprime(p) and p not in basis
        sampler.setup(p)
        sampler.coord(x)
        assert z and sampler.evaluate(w, v, K) == z and pow(z * h, (p - 1) // 2, p) == 1
        A.append(character(p, basis))
    assert nmod_mat(A, 2).rank() == len(basis)


def norm_witness(K, h, scale, basis):
    assert all(supported(n, basis[1:]) for n in [K, h, scale])
    bad = [p for p in [0] + basis[1:] if hilbert(K, h * scale, p) < 0]
    if bad:
        raise ArithmeticError(("No rational norm", bad))
    from cypari import pari

    a, b, t = map(int, pari.qfsolve(pari.matdiagonal([1, -K, -h * scale])))
    assert t and a * a - K * b * b == h * scale * t * t
    return [a, b, t]


def recover_for(o, T, b, K, S, seventh, obj, hints=None):
    idx = obj.index(b)
    support = extra_primes(idx, S, hints)
    basis = [-1] + S + support
    chars, h = samples(o, T, b, K, basis)
    certify(o, T, b, K, basis, chars, h)
    print("coefficient index", idx, "new support", support, "h", h, flush=True)
    norm = norm_witness(K, h, seventh, basis)
    return {
        "index": [idx.numerator, idx.denominator],
        "support": support,
        "chars": chars,
        "h": h,
        "norm": norm,
        "scale": seventh,
    }


def recover(i, b, seventh, path=Path("."), hints=None):
    e, o, l, _, T = get(i, Path(path), verify=False)
    K = discriminant(e)
    return recover_for(
        o, T, b, K, e["S"][1:], seventh, companion(o, l, K, SIXTH[i]), hints
    )


def verify(o, T, b, K, S, seventh, obj, data):
    idx = obj.index(b)
    if "index" in data:
        assert idx == R(*data["index"])
    basis = [-1] + S + extra_primes(idx, S, data.get("support"))
    certify(o, T, b, K, basis, data["chars"], data["h"])
    a, b0, t = map(R, data["norm"])
    assert t and a * a - K * b0 * b0 == seventh * data["h"] * t * t
    out = obj.scale(b, data["norm"][:2])
    return *rows(out), obj.content(out)
