"""Search for isotropic polar sections of quadrics over quadratic fields.

The lattice and congruence are optional search hints. Failure has no
arithmetic meaning. Verify the returned vector by constructing the tangent.
"""

from itertools import combinations
from math import gcd
from random import Random

from build_five import P, block, getdata, mat, parts
from build_eta6 import VECTORS


def targets(Q, nf):
    d = Q.matdet()
    assert d and all(z.lift().denominator() == 1 for c in Q for z in c)
    diag = []
    B = Q
    for j in range(4):
        a = B[j, j]
        if not a:
            raise ValueError("change basis so all leading minors are nonzero")
        diag.append(a)
        B = B - B[j] * B[j].mattranspose() / a
    primes = sorted({2, *map(int, d.norm().factor()[0])})
    out = []
    for q in primes:
        for p in nf.idealprimedec(q):
            s = nf.nfhilbert(-1, -d, p)
            for a, b in combinations(diag, 2):
                s *= nf.nfhilbert(a, b, p)
            out.append((p, int(s)))
    return out


def real_ok(Q, u, D):
    if D < 0:
        return True
    # Over each real embedding test the signature of the orthogonal section.
    y = Q * u
    a = (u.mattranspose() * y)[0]
    i = next(j for j, v in enumerate(u) if v)
    W = P.matconcat([a * e - y[j] * u for j, e in enumerate(P.matid(4)) if j != i])
    B = W.mattranspose() * Q * W

    def sign(z, sgn):
        a, b = z.lift().polcoef(0), z.lift().polcoef(1) * sgn
        if a * a > D * b * b:
            return 1 if a > 0 else -1
        return 1 if b > 0 else -1

    if not B.matdet():
        return False
    for s in (-1, 1):
        d2 = B[0, 0] * B[1, 1] - B[0, 1] ** 2
        if d2 and sign(d2, s) > 0 and sign(B[0, 0] * B.matdet(), s) > 0:
            return False
    return True


def search(Q, D, lattice=None, congruence=None, early=(), seed=127, limit=10000):
    """Q is a symmetric integral 4 by 4 matrix over Q[t]/(t^2-D).

    Optional congruence (matrix,modulus) restricts coefficients in lattice
    coordinates. Early lists rational primes to test first.
    """
    nf = P.nfinit(P(f"t^2-({D})"))
    W = P.matid(4) if lattice is None else lattice
    assert W.matdet() and W.denominator() == 1
    d = Q.matdet()
    cond = targets(Q, nf)
    cond.sort(
        key=lambda pb: (
            early.index(int(pb[0][0])) if int(pb[0][0]) in early else len(early)
        )
    )
    bad = {int(p[0]) for p, b in cond}
    rng = Random(seed)
    if not early:
        # First test places most frequently rejecting small trial vectors.
        def acceptance(pb):
            p, b = pb
            good = 0
            for _ in range(12):
                u = P([rng.randint(-10, 10) for _ in range(4)]).Col()
                a = (u.mattranspose() * Q * u)[0]
                good += int(bool(a) and nf.nfhilbert(a, d, p) == b)
            return good

        cond.sort(key=acceptance)
    counts = [0, 0, 0, 0]
    for j in range(limit):
        counts[0] += 1
        N = int(2 + j**0.4)
        z = [rng.randint(-N, N) for _ in range(4)]
        if congruence is not None:
            T, q = congruence
            if sum(a * b * c for a, row in zip(z, T) for b, c in zip(row, z)) % q:
                continue
        x = W * P(z).Col()
        w = x.python()
        if gcd(*w) != 1:
            continue
        h = (x.mattranspose() * Q * x)[0]
        if not h:
            continue
        counts[1] += 1
        if any(nf.nfhilbert(h, d, p) != b for p, b in cond):
            continue
        counts[2] += 1
        if not real_ok(Q, x, D):
            continue
        counts[3] += 1
        if any(
            nf.nfhilbert(h, d, p) != 1
            for q in h.norm().factor()[0]
            if int(q) not in bad
            for p in nf.idealprimedec(q)
        ):
            continue
        return w, counts
    return None, counts


def replay(i):
    P.setrand(1)
    _, _, _, _, _, Q, _, _, _, _, _, D, _ = getdata(f"eta5_{i}.json")
    R = Q / block(*parts(Q)).content()
    if i == 12:
        W = mat([[1, 0, 2, -6], [-3, 6, -4, -1], [2, -1, -6, -4], [4, 2, 0, 6]])
        assert abs(W.matdet()) == 1856
        T = (W.mattranspose() * parts(R)[0] * W).python()
        w, c = search(R, D, W, (T, 89), early=(13, 29, 43, 89, 2))
    else:
        w, c = search(R, D)
    print(i, w, c, flush=True)
    assert w == VECTORS[i]


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    for i in [12, 16]:
        replay(i)
