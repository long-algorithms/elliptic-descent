"""Check the normalized companion over K and its two norm identities."""

from fractions import Fraction
from math import isqrt

from sympy import primerange

from core16 import (
    K,
    Mat,
    Q,
    W,
    array,
    bar,
    compute,
    const,
    cut,
    equal,
    form,
    l,
    lin,
    load,
    mons,
    o,
    one,
    parts,
    pull,
    read,
    scale,
    space,
    tuples,
)
from residue import roots


def check_plane(data):
    """The plane is tangent to a smooth member of the original pencil over E."""
    from itertools import permutations
    from math import prod

    from core16 import x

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
            sign = (-1) ** sum(a > b for i, a in enumerate(perm) for b in perm[i + 1 :])
            terms.append(sign * prod(A[i][j] for i, j in enumerate(perm)))
        return cut(sum(terms) % (z * z - q))

    assert det(A)
    assert not det([row + [v] for row, v in zip(A, line, strict=True)] + [line + [0]])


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

    assert all(nonsquare(z) for z in (q, d, cut(d * q)))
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
    from pushout import cons

    ev, od, c = cons(o)

    def qq(f):
        return Q(f.numerator, f.denominator)

    v0, v1 = [
        form(list(map(qq, a)), mons(j)) / qq(c * 10230) for a, j in [(ev, 4), (od, 3)]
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
    assert equal(
        2 * (B(L, L) - q * B(M, M) + P**2 - q * Q1**2 + d * (B(Z, Z) - q * B(V, V)))
        - cc * pull(T7, y, y),
        2,
    )
    assert not equal(pull(T7, y, list(map(Q, l["l0"]))), 2)
    u, v = map(one, data["mu"])
    assert cut((u * u - q * v * v) * cc) == 1
    print("tangent and norm identities", flush=True)


def rebuild(data):
    forms = compute(data)
    return scale([array(z, i) for i, z in enumerate(forms, 1)], data["multiplier"])


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    data = read("theta7.json")
    check_geom(data)
