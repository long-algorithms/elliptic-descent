"""Independent exact checks of quartic pencils over Q(sqrt(k)).

Run python quartic9.py 12 16 in the directory of pair9_{i}_{j}.json.
Place the numbered certificates from the preceding stages in the same directory.
For the second pencil the two blocks of four rows are reversed.
"""

import json
import sys
from itertools import combinations, combinations_with_replacement
from math import isqrt
from pathlib import Path

from flint import fmpq as Q
from flint import fmpq_mat as Mat
from flint import nmod_mat, nmod_poly
from sympy import primerange, sqrt_mod


def mons(n):
    return list(combinations_with_replacement(range(4), n))


IJ = mons(2)


def key(i, j):
    return IJ.index(tuple(sorted((i, j))))


def quadratic(k):
    assert k < 0 or isqrt(k) ** 2 != k

    class L:
        D = k

        def __init__(self, a=0, b=0):
            if isinstance(a, L):
                self.a, self.b = a.a, a.b
            else:
                self.a, self.b = Q(a), Q(b)

        def __eq__(self, b):
            if not isinstance(b, L):
                b = L(b)
            return self.a == b.a and self.b == b.b

        def __bool__(self):
            return bool(self.a or self.b)

        def __neg__(self):
            return L(-self.a, -self.b)

        def __add__(self, c):
            if isinstance(c, L):
                return L(self.a + c.a, self.b + c.b)
            return L(self.a + c, self.b)

        __radd__ = __add__

        def __sub__(self, c):
            return self + (-c)

        def __rsub__(self, c):
            return -self + c

        def __mul__(self, c):
            if not isinstance(c, L):
                return L(self.a * c, self.b * c)
            return L(self.a * c.a + k * self.b * c.b, self.a * c.b + self.b * c.a)

        __rmul__ = __mul__

        def __truediv__(self, c):
            if not isinstance(c, L):
                return L(self.a / c, self.b / c)
            return self * L(c.a, -c.b) / (c.a * c.a - k * c.b * c.b)

        def save(self):
            return [str(self.a), str(self.b)]

        def sqrt(self):
            n = self.a * self.a - k * self.b * self.b

            def root(x):
                if x < 0:
                    return None
                a, b = int(x.numerator), int(x.denominator)
                u, v = isqrt(a), isqrt(b)
                if u * u == a and v * v == b:
                    return Q(u, v)

            y = root(n)
            assert y is not None, "nonsquare norm"
            for s in (y, -y):
                a = root((self.a + s) / 2)
                if a:
                    b = L(a, self.b / (2 * a))
                    assert b * b == self
                    return b
            a = root(self.a / k)
            assert a is not None, "square root outside field"
            b = L(0, a)
            assert b * b == self
            return b

    return L


def solution(A, b, rank):
    """Rational restriction of scalars. Set free variables to zero."""
    assert len(A) == len(b)
    L = type(b[0])
    m = len(A[0])
    z = []
    for w, v in zip(A, b, strict=True):
        a = [x.a for x in w]
        c = [x.b for x in w]
        z.append(a + [x * L.D for x in c] + [v.a])
        z.append(c + a + [v.b])
    M, r = Mat(z).rref()
    assert r == 2 * rank, ("rank", r, rank)
    u = [Q(0)] * (2 * m)
    for i in range(r):
        j = next(j for j in range(2 * m + 1) if M[i, j])
        assert j < 2 * m, "inconsistent"
        u[j] = M[i, 2 * m]
    x = [L(u[j], u[m + j]) for j in range(m)]
    assert all(
        sum(s * t for s, t in zip(row, x, strict=True)) == v
        for row, v in zip(A, b, strict=True)
    )
    return x


def quad(a, b):
    return [a[i] * b[j] + (a[j] * b[i] if i != j else 0) for i, j in IJ]


def form_matrix(a):
    return [[a[key(i, j)] / (1 if i == j else 2) for j in range(4)] for i in range(4)]


def square(S, F, target):
    """Find the rank one form in the affine plane over target."""
    T = solution([list(row) for row in zip(*S, strict=True)], target, 8)
    H = [form_matrix(q) for q in [T, *F]]

    def poly(i, j):
        return [h[i][j] for h in H]

    def prod(a, b):
        x, y, z = a
        r, s, t = b
        return [x * r, x * s + y * r, x * t + z * r, y * s, y * t + z * s, z * t]

    B = []
    for i, j in combinations(range(4), 2):
        for k, l in combinations(range(4), 2):
            p = prod(poly(i, k), poly(j, l))
            q = prod(poly(i, l), poly(j, k))
            B.append([x - y for x, y in zip(p, q, strict=True)])
    c, d, cc, cd, dd = solution([r[1:] for r in B], [-r[0] for r in B], 5)
    assert (cc, cd, dd) == (c * c, c * d, d * d)
    z = [t + c * f + d * g for t, f, g in zip(T, *F, strict=True)]
    M = form_matrix(z)
    i = next(i for i in range(4) if M[i][i])
    a = M[i][i].sqrt()
    b = [x / a for x in M[i]]
    assert quad(b, b) == z
    assert [
        sum(x * y for x, y in zip(col, z, strict=True)) for col in zip(*S, strict=True)
    ] == target
    return b


def project(o, n):
    """Right multiplication tests equality modulo the quadrics."""
    I = mons(n)
    rows = []
    for q in ("F", "G"):
        for mon in mons(n - 2):
            a = [Q(0)] * len(I)
            for c, ij in zip(o[q], IJ, strict=True):
                a[I.index(tuple(sorted(ij + mon)))] += Q(c)
            rows.append(a)
    H, r = Mat(rows).rref()
    assert r == len(rows)
    piv = [next(j for j in range(len(I)) if H[i, j]) for i in range(r)]
    free = [j for j in range(len(I)) if j not in piv]
    return Mat(
        [
            [-H[piv.index(i), j] if i in piv else int(i == j) for j in free]
            for i in range(len(I))
        ]
    )


def apply(v, M):
    L = type(v[0])
    z = Mat([[u.a for u in v], [u.b for u in v]]) * M
    return [L(z[0, j], z[1, j]) for j in range(z.ncols())]


def setup(i, j, src, pair):
    def load(name):
        return json.loads((src / f"{name}.json").read_text())

    o = load(f"dlfour{i}_1")
    l = load(f"comp7_{i}")
    b = load(f"beta_{i}")
    f = load(f"lift7_{i}")
    O = [o, l][j]
    L = quadratic(O["D"])

    def vals(row):
        return [L(Q(*a), Q(*b)) for a, b in row]

    l0 = list(map(Q, l["l0"]))
    M = Mat([[Q(x) for x in row] for row in l["transfer"]])
    P = project(o, 2)
    J = project(o, 3)
    A = vals(O["L"])
    H = (
        Mat([quad([Q(int(i == h)) for i in range(4)], l0) for h in range(4)])
        * M.transpose()
    )
    if j:
        R = vals(l["plane"])
        mu = L(*f["mu"][:2])
    else:
        B = H * P
        R = solution(
            [[L(B[h, g]) for h in range(4)] for g in range(B.ncols())],
            apply(vals(o["cross"]), P),
            4,
        )
        mu = L(*b[:2])
    S, F = json.loads(pair.read_text())
    S = [[L(*v) for v in col] for col in S]
    F = [[L(*v) for v in col] for col in F]
    assert (
        len(S) == 10
        and all(len(c) == 8 for c in S)
        and len(F) == 2
        and all(len(c) == 10 for c in F)
    )
    target = [2 * mu * a for a in A + R]
    return S, F, target, M, P, H, J


def smooth(S, F):
    """Certify rank and smoothness at one split odd prime."""
    from itertools import permutations
    from math import prod

    k = S[0][0].D
    assert all(
        not sum(a * b for a, b in zip(row, col, strict=True))
        for row in F
        for col in zip(*S, strict=True)
    )
    for p in primerange(101, 5000):
        if pow(k, (p - 1) // 2, p) != 1:
            continue
        r = int(sqrt_mod(k, p))

        def redq(q, p=p):
            return int(q.numerator) * pow(int(q.denominator), -1, p) % p

        def red(v, p=p, r=r):
            return (redq(v.a) + r * redq(v.b)) % p

        try:
            m = [[red(v) for v in row] for row in S]
            q = [[red(v) for v in row] for row in F]
        except ValueError:
            continue
        if nmod_mat(m, p).rank() != 8 or nmod_mat(q, p).rank() != 2:
            continue
        # Twice each symmetric matrix avoids fractions in the pencil.
        B = [
            [
                nmod_poly([a[key(i, j)] * (2 if i == j else 1) for a in q], p)
                for j in range(4)
            ]
            for i in range(4)
        ]
        h = nmod_poly([], p)
        for pi in permutations(range(4)):
            s = (-1) ** sum(pi[i] > pi[j] for i, j in combinations(range(4), 2))
            h += s * prod(B[i][pi[i]] for i in range(4))
        if h.degree() == 4 and h.gcd(h.derivative()).degree() == 0:
            return p, r
    raise AssertionError("No smooth split reduction")


def veronese(S, M, P, H, J, swap):
    """Check products in the even and odd pieces of H^0(2H) on the double cover."""
    if swap:
        S = [col[4:] + col[:4] for col in S]
    # In the even summand use x_i x_j and y_i y_j = M_ij(x).
    # In the odd summand multiply x_i y_j by w, using H_j=w*y_j.
    # Multiplication by w on sections is injective.
    ix = mons(3)
    A = []
    for i in range(4):
        for j in range(4):
            row = [Q(0)] * 20
            for k, mon in enumerate(IJ):
                row[ix.index(tuple(sorted((i, *mon))))] += H[j, k]
            A.append(row)
    B = Mat(A) * J
    assert B.rank() == 8 and P.rank() == 8
    C = M.transpose() * P
    reps = {}
    dp, dy, dm = [], [], []
    for r, s in combinations_with_replacement(range(10), 2):
        idx = tuple(sorted((*IJ[r], *IJ[s])))
        a, b = S[r], S[s]
        x = quad(a[:4], b[:4])
        y = quad(a[4:], b[4:])
        z = [a[i] * b[j + 4] + b[i] * a[j + 4] for i in range(4) for j in range(4)]
        if idx not in reps:
            reps[idx] = (x, y, z)
            continue
        for v, old, bucket in zip((x, y, z), reps[idx], (dp, dy, dm), strict=True):
            bucket.append([u - w for u, w in zip(v, old, strict=True)])
    assert len(reps) == 35 and len(dp) == len(dy) == len(dm) == 20
    for attr in ("a", "b"):

        def proj(A, attr=attr):
            return Mat([[getattr(v, attr) for v in row] for row in A])

        assert not any((proj(dp) * P + proj(dy) * C).entries()), "even relations"
        assert not any((proj(dm) * B).entries()), "odd relations"
    return len(dp)


def run(i, j, src=None, path=Path(".")):
    if src is None:
        src = path
    S, F, target, M, P, H, J = setup(i, j, src, path / f"pair9_{i}_{j}.json")
    pr = smooth(S, F)
    print(i, j, "split prime", pr, flush=True)
    rank = veronese(S, M, P, H, J, j)
    print(i, j, "Veronese relations", rank, flush=True)
    v = square(S, F, target)
    witness = path / f"line_{i}_{j}.json"
    if witness.exists():
        assert json.loads(witness.read_text()) in [
            [(s * x).save() for x in v] for s in (1, -1)
        ]
    print(i, j, "rank 8, smooth, square verified over field", v[0].D, flush=True)
    return v


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    for i in map(int, sys.argv[1:] or [12, 16]):
        for j in range(2):
            run(i, j)
