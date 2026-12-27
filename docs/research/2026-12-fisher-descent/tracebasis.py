"""Build the trace lattice of a nonsplit octic from the four tangent planes."""

from descent import P as p, mat, curved, det
from make8 import field
from pushout import cons
import json
from math import isqrt

o = json.load(open("cover8.json"))
D = o["D"]
t = p(f"Mod(t,t^2-{D})")
load, dump = field(t)
d = load(o["d"])
m = o["m"]
A, B = 2 * curved(o["F"]), 2 * curved(o["G"])
H = det(A, B)
H /= H.content()
h = next(q for q in p.nffactor(t.mod(), H)[0] if q.poldisc() == d)
L, Z, R = [p([load(x) for x in o[k]]).Col() for k in ("L", "Z", "cross")]
beta = (
    1674430678894159878792723677300947472503768194
    + 86297335720578045581755366202937134460533 * t
)
co = cons(o)[2] * 10230
cq = beta.norm() * p(co.numerator) / co.denominator
C = p(isqrt(int(cq.numerator()))) / isqrt(int(cq.denominator()))
assert C * C == cq


def extmul(x, y):
    a, b = x
    u, v = y
    return a * u + d * b * v, a * v + b * u


def col(a, b):
    return p([x.lift().polcoef(j) for x in [a, b] for j in (0, 1)]).Col()


def M(x, y):
    return p.matconcat(
        [col(*extmul((x, y), b)) for b in [(1, 0), (t, 0), (0, 1), (0, t)]]
    )


def basis():
    k = H.pollead()
    x = p("x")
    pol = k**3 * H.subst(x, x / k)
    primes = p.factor(H.poldisc() * k)[0]
    bas = p("nfbasis")([pol, primes])
    U = M(-k * h.polcoef(1) / 2, k / 2)
    V = p.matconcat([(U**j)[0] for j in range(4)])
    return V * mat([[f.polcoef(i) for f in bas] for i in range(4)])


def content(T):
    G = p.matconcat([M(beta * x, beta * y) * T for x, y in zip(L, Z)])
    J = T**-1 * G
    return (J / J.content()).mathnf() * J.content()


def diagonal(Z):
    return p.matconcat(
        [
            p.matconcat([Z if i == j else Z * 0 for i in range(4)]).mattranspose()
            for j in range(4)
        ]
    ).mattranspose()


def blocks(grid):
    return p.matconcat([p.matconcat(row).mattranspose() for row in grid]).mattranspose()


def root(Z):
    # A change of lattice, with no assertion of ideal square root at ramified primes.
    U, V, W = Z.matsnf(1)
    vals = []
    for i in range(4):
        f = W[i, i]
        b = 1
        for q in [2, 3, 5, 7, 11, 13, 23, 31, 163, 2801, 5059]:
            k = int(f.valuation(q))
            b *= q ** (k // 2)
            f /= q**k
        r = isqrt(int(f))
        # Remove square factors in the Smith coordinates.
        assert r * r == f
        vals.append(b * r)
    U = U**-1 * p.matdiagonal(vals)
    return U.mathnf()


def geom():
    T = basis()
    J = content(T)
    e = J.content()
    T = T * root(J / e)
    T = T * ((T / T.content()).qflll())
    b = beta / e
    H = M(-h.polcoef(1) / 2, -p(1) / 2)
    W = blocks(
        [[H * A[i, j] + p.matid(4) * B[i, j] for j in range(4)] for i in range(4)]
    )
    V = blocks([[M(b * x, b * y)] for x, y in zip(L, Z)])
    print("ran", W.matrank(), V.matrank())
    R = W.matker()
    U = W.matinverseimage(V)
    assert U.ncols() == 4

    # U first column corresponds to one solution W v = ell.
    def times(Q):
        return blocks(
            [
                [
                    M(Q[i, j] + t * Q[i + 1, j], Q[i + 2, j] + t * Q[i + 3, j])
                    for i in range(0, 16, 4)
                ]
                for j in range(Q.ncols())
            ]
        )

    G = blocks([[times(R)], [times(U)]])
    assert G.matrank() == 8 and G * V == G * V * 0
    Y = diagonal(T)
    P = (G * Y).matkerint()
    X = Y * P
    print("lattice", len(str(P)), len(str(X)), flush=True)
    return X, b, e


def reduce(X, b, prec=2400):
    # Numerical weights only choose a unimodular basis. No rank test uses them.
    p.set_real_precision(prec)
    j = 0
    for a in [-1, 1]:
        u = a * p(D).sqrt(precision=4 * prec)

        def emb(r):
            return r.lift().subst("t", u)

        for sign in [1, -1]:
            v = sign * emb(d).sqrt(precision=4 * prec)
            z = p([1, u, v, u * v])
            K = blocks(
                [
                    [z.Mat() if i == k else z.Mat() * 0 for i in range(4)]
                    for k in range(4)
                ]
            )
            a0 = K * X
            q = K * blocks([[col(b * x, b * y)] for x, y in zip(L, Z)])
            j += (a0.conj().mattranspose() * a0).real() / q.norml2().sqrt(
                precision=4 * prec
            )
    q = int(max(j[i, i].exponent() for i in range(8)))
    B = (j * p(2) ** (prec * 2 - q)).round()
    P = B.qflllgram()
    p.set_real_precision(100)
    assert abs(P.matdet()) == 1
    return X * P


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions are required")
    X, b, e = geom()
    Y = reduce(X, b)
    print(len(str(Y)))
    json.dump(
        [[[str(Y[i, j]) for j in range(8)] for i in range(16)], str(e)],
        open("rebuilt-tspace.json", "w"),
    )
