"""Parameterized version of core16 and geometry16 from the Fisher certificate."""

from fractions import Fraction
from functools import lru_cache
from math import gcd, isqrt, lcm
from types import SimpleNamespace

from flint import fmpz_mat
from sympy import primerange

from audit_octic import Mat, Q, form, mons, projector, ring, t, tuples, x
from check_five import reconstruct
from residue import roots


def rows(b):
    return [[[Fraction(u[j]) for u in q] for q in b] for j in range(2)]


def companion(o, l, K, k):
    mod = t * t - K
    space = projector(o)
    W = form(o["f"], mons(2)) / o["m"]

    def one(a):
        return Q(a[0]) + t * Q(a[1])

    def load(a):
        return [one(k) for k in a]

    def lin(a):
        return form(a, x)

    def cross(a, b):
        return [
            a[i] * b[j] + (a[j] * b[i] if i != j else 0) for i, j in tuples(range(4), 2)
        ]

    def cut(a):
        return a % mod

    def bar(a):
        return a.compose(*x, -t)

    def parts(a):
        a = cut(a)
        p = a.subs({"t": 0})
        return p, (a - p) // t

    def const(a):
        z = a.to_dict()
        f = z.pop((0,) * 5, 0)
        assert not z
        return Q(f)

    def inv(a):
        return bar(a) / const(cut(a * bar(a)))

    def pull(V, u, v):
        return cut(form(cross(u, v), V))

    def equal(a, d):
        return not any(space(list(parts(a)), d).entries())

    def div(a, b, d):
        num, den = a, b
        # division by a quadric on C over K
        a = cut(a * bar(b))
        b = cut(b * bar(b))
        T = space([b * m for m in mons(d)] + list(parts(a)), d + 4).rref()[0]
        c = [ring.constant(0)] * len(mons(d))
        for row in T.tolist():
            if not any(row):
                continue
            j = next(i for i, z in enumerate(row) if z)
            assert j < len(c)
            c[j] = one(row[-2:])
        out = form(c, mons(d))
        assert equal(num - den * out, d + 2)
        return out

    def array(f, d):
        a, b = parts(f)
        z0, z1 = a.to_dict(), b.to_dict()
        return [
            [str(z.get(next(iter(m.to_dict())), 0)) for z in (z0, z1)] for m in mons(d)
        ]

    def compute(data):
        T = [form(list(map(Q, v)), mons(2)) for v in zip(*l["transfer"])]
        p0, p1 = [lin(load(u)) for u in data["plane"]]
        (l0, l1), (_z0, _z1) = [[load(u) for u in row] for row in data["tangent"]]
        q = one(data["q"])
        y = load(data["y"])
        cc = one(data["cc"])
        h = pull(T, y, list(map(Q, l["l0"])))
        u, v = map(one, data["mu"])
        A, B = zip(
            *[
                [form(load(s), mons(j)) for s, j in zip(f, (3, 2))]
                for f in data["forms"]
            ]
        )

        def with_y(X):
            a, b = form(l0, X), form(l1, X)
            return cut(u * a + q * v * b), cut(2 * W * (p0 * a - q * p1 * b) * inv(cc))

        a, b = with_y(A)
        c, d = with_y(B)
        if "sections" in data:
            # Check the claimed quotients by multiplication. This avoids solving
            # two systems over the quadratic field in every replay.
            pieces = data["sections"]
            assert len(pieces) == 4
            f1, f2, f3, f4 = [
                form(load(row), mons(j)) for j, row in enumerate(pieces, 1)
            ]
            m = one(data["multiplier"])
            assert cut(m) and not equal(h, 2)
            assert cut(f1 - m * (u * p0 + q * v * p1)) == 0
            assert equal(2 * f2 - m * h, 2)
            assert equal(f3 * h - m * (a * h + d), 5)
            assert equal(f4 * h - m * (W * c * h + b), 6)
            return pieces
        return [
            cut(u * p0 + q * v * p1),
            h / 2,
            cut(a + div(d, h, 3)),
            cut(W * c + div(b, h, 4)),
        ]

    # integral lattice of the quotient, retained for content computations
    @lru_cache(None)
    def lattice(d):
        if d == 1:
            return fmpz_mat([[int(i == j) for j in range(4)] for i in range(4)])

        def col(y):
            f = y.to_dict()
            return [int(f.get(next(iter(m.to_dict())), 0)) for m in mons(d)]

        M = fmpz_mat(
            [col(form(o[k], mons(2)) * m) for k in ["F", "G"] for m in mons(d - 2)]
        ).transpose()
        H, T = M.hnf(transform=True)
        assert H == T * M and abs(T.det()) == 1 and M.rank() == len(mons(d)) - 4 * d
        assert all(
            not H[i, j] for i in range(M.rank(), H.nrows()) for j in range(H.ncols())
        )
        return fmpz_mat(T.tolist()[-4 * d :])

    def coeffs(a):
        out = []
        for j, q in enumerate(a, 1):
            V = Mat([[Q(y) for y in row] for row in q])
            out.extend((Mat(lattice(j)) * V).tolist())
        return out

    def prim(rows):
        d = lcm(*(int(y.denominator) for row in rows for y in row))
        z = [[int(y * d) for y in row] for row in rows]
        return z, d

    def hnf(a):
        z, d = prim(coeffs(a))
        B = fmpz_mat(z + [[K * y, x] for x, y in z]).hnf()
        H = fmpz_mat(B.tolist()[:2])
        return H, d

    def scale(a, s):
        return [
            array(cut(form(load(q), mons(d)) * one(s)), d) for d, q in enumerate(a, 1)
        ]

    def check_plane(data):
        """The plane is tangent to a smooth member of the original pencil over E."""
        from itertools import permutations
        from math import prod

        z = x[0]
        q = one(data["q"])
        parameter = one(data["center"]) + z
        line = [one(a) + z * one(b) for a, b in zip(*data["plane"], strict=True)]
        J = list(tuples(range(4), 2))

        def entry(i, j):
            pos = J.index(tuple(sorted((i, j))))
            return (2 if i == j else 1) * (parameter * o["F"][pos] + o["G"][pos])

        A = [[entry(i, j) for j in range(4)] for i in range(4)]

        def det(A):
            n = len(A)
            terms = []
            for perm in permutations(range(n)):
                sign = (-1) ** sum(
                    a > b for i, a in enumerate(perm) for b in perm[i + 1 :]
                )
                terms.append(sign * prod(A[i][j] for i, j in enumerate(perm)))
            return cut(sum(terms) % (z * z - q))

        assert det(A)
        assert not det(
            [row + [v] for row, v in zip(A, line, strict=True)] + [line + [0]]
        )

    def no_common_zero(data):
        # All quartic equations and both rows of products with y_i must vanish.
        # Full rank in degree three at one split prime proves full rank in characteristic zero.
        from itertools import combinations_with_replacement as inds

        from residue import rat

        for p in primerange(101, 3000):
            rt = roots(p)
            r = rt[K % p]
            if r <= 0:
                continue

            def k(a, p=p, r=r):
                return (rat(a[0], p) + r * rat(a[1], p)) % p

            try:
                eps = rt[k(data["q"])]
                if eps <= 0:
                    continue
                U = [[k(z) for z in row] for row in data["transfer"]]
                L = [
                    [(k(v) + eps * k(w)) % p for v, w in zip(a, b)]
                    for a, b in data["tangent"]
                ]
            except ValueError:
                continue
            J = list(inds(range(4), 2))
            F = [o["F"], o["G"]]
            for row in L:
                for i in range(4):
                    F.append(
                        [
                            sum(
                                row[j] * U[J.index(tuple(sorted((i, j))))][a]
                                for j in range(4)
                            )
                            % p
                            for a in range(10)
                        ]
                    )
            from flint import nmod_mat

            R = list(inds(range(4), 3))
            V = []
            for q in F:
                for i in range(4):
                    z = [0] * 20
                    for h, a in zip(J, q):
                        z[R.index(tuple(sorted((*h, i))))] = a % p
                    V.append(z)
            if nmod_mat(V, p).rank() == 20:
                return p, r, eps
        raise ValueError("No full-rank specialization")

    def check_geom(data):
        if "center" in data:
            check_plane(data)
        q = one(data["q"])
        d = one(data["delta"])

        def nonsquare(x):
            r = Fraction(str(const(cut(x * bar(x)))))
            return (
                r < 0
                or isqrt(r.numerator) ** 2 != r.numerator
                or isqrt(r.denominator) ** 2 != r.denominator
            )

        assert q and d and nonsquare(q)
        print("split specialization", no_common_zero(data), flush=True)
        T = [2 * form(load(z), mons(2)) for z in data["transfer"]]
        C = space([parts(v)[0] for v in T], 2)
        D = space([parts(v)[1] for v in T], 2)
        R = C.tolist()
        I = D.tolist()
        assert (
            Mat(
                [r + [K * x for x in s] for r, s in zip(R, I)]
                + [s + r for r, s in zip(R, I)]
            ).rank()
            == 16
        )

        ev, od, _ = reconstruct(o)

        def qq(f):
            return Q(f.numerator, f.denominator)

        v0, v1 = [
            form(list(map(qq, a)), mons(j)) / qq(Fraction(k))
            for a, j in [(ev, 4), (od, 3)]
        ]
        Y = [
            [form(load(s), mons(j)) for s, j in zip(f, (3, 2), strict=True)]
            for f in data["forms"]
        ]
        assert len(Y) == 4 and len(T) == 10
        for H, ((a, b), (e, f)) in zip(T, tuples(Y, 2), strict=True):
            assert equal(a * e + W * b * f - H * v0, 6)
            assert equal(a * f + b * e - H * v1, 5)
        print("all ten products and rank", flush=True)
        P, Q1 = [lin(load(v)) for v in data["plane"]]
        (L, M), (Z, V) = [[load(z) for z in row] for row in data["tangent"]]

        def B(v, w):
            return pull(T, v, w)

        assert equal(
            B(L, L) + q * B(M, M) - d * (B(Z, Z) + q * B(V, V)) - P**2 - q * Q1**2, 2
        )
        assert equal(B(L, M) - d * B(Z, V) - P * Q1, 2)
        T7 = [form(list(map(Q, z)), mons(2)) for z in zip(*l["transfer"])]
        y = load(data["y"])
        cc = one(data["cc"])
        sign = data.get("sign", 1)
        assert sign in (-1, 1)
        assert equal(
            2
            * (
                B(L, L)
                - q * B(M, M)
                + P**2
                - q * Q1**2
                + sign * d * (B(Z, Z) - q * B(V, V))
            )
            - cc * pull(T7, y, y),
            2,
        )
        assert not equal(pull(T7, y, list(map(Q, l["l0"]))), 2)
        u, v = map(one, data["mu"])
        assert cut((u * u - q * v * v) * cc) == 1
        print("tangent and norm identities", flush=True)

    def rebuild(data):
        forms = compute(data)
        if "sections" in data:
            return forms
        return scale([array(z, i) for i, z in enumerate(forms, 1)], data["multiplier"])

    def index(b):
        H, d = hnf(b)
        z, e = prim(coeffs(b))
        V = z + [[K * y, x] for x, y in z]
        g = gcd(*(x * w - y * v for i, (x, y) in enumerate(V) for v, w in V[:i]))
        assert g and g * d * d == abs(int(H.det())) * e * e
        return Fraction(g, e * e)

    def content(b):
        z, d = prim(coeffs(b))
        g = gcd(*(y for x, y in z))
        assert g
        return Fraction(g, d)

    return SimpleNamespace(
        check=check_geom,
        rebuild=rebuild,
        scale=scale,
        index=index,
        content=content,
        coeffs=coeffs,
        hnf=hnf,
    )
