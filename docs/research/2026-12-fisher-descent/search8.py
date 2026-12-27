"""Point search with two coprime Taylor lattices, exact height bound."""

from flint import fmpz_mat, nmod_mat
from itertools import product
from collections import Counter
from residue import mon, dot
import json


def join(A, B, det):
    # Row i reduces to B[i,i] times row i of A at the first prime,
    # and A[i,i] times row i of B at the other. Retain the full diagonal.
    m = primeprod
    C = fmpz_mat(
        [
            [
                (A[i][j] * B[i][i] * crt + B[i][j] * A[i][i] * (1 - crt)) % m
                if j != i
                else A[i][i] * B[i][i]
                for j in range(8)
            ]
            for i in range(8)
        ]
    )
    V = C.lll()
    assert abs(V.det()) == det
    return V


def test(V, H, q):
    B, d = V.inv().numer_denom()
    sizes = [int(H * sum(abs(a) for a in r) // d) for r in B.transpose().tolist()]
    active = [i for i, b in enumerate(sizes) if b]
    if not active:
        return (0, 0), []
    U = [[int(j) for j in r] for r, m in zip(V.tolist(), sizes) if m]
    if len(active) <= 5:
        p = 1000003
        images = [mon([c % p for c in x]) for x in U]
        for i, a in enumerate(U):
            for b in U[:i]:
                images.append(mon([(c + d) % p for c, d in zip(a, b)]))
        C = nmod_mat([[z % p for z in v] for v in images], p) * q
        if C.rank() == len(images):
            return (len(active), 0), []
    hits = []
    count = 0
    for z in product(*(range(-sizes[j], sizes[j] + 1) for j in active)):
        if next((i for i in z if i), 0) <= 0:
            continue
        count += 1
        y = [sum(a * b for a, b in zip(r, z)) for r in zip(*U)]
        if max(map(abs, y)) > H:
            continue
        if not any(dot(f, mon(y), 1000003) for f in Q):
            hits.append(y)
    return (len(active), count), [
        y for y in hits if all(sum(a * b for a, b in zip(f, mon(y))) == 0 for f in Q)
    ]


def row(A):
    D = Counter()
    hits = []
    for B in Y:
        V = join(A, B, det)
        (n, c), z = test(V, H, q)
        D[n] += 1
        D["tested"] += c
        hits.extend(z)
    return D, hits


def run(P, R, X, L, bound, qs, workers):
    global Y, H, Q, q, det, crt, primeprod
    primeprod = (P * R) ** 7
    crt = R**7 * pow(R**7, -1, P**7)
    det = (P * R) ** 28
    H = bound
    Q = qs
    q = nmod_mat([[x % 1000003 for x in f] for f in Q], 1000003).transpose()

    Y = [[[int(s) for s in r] for r in M.tolist()] for M in L]
    from multiprocessing import get_context

    with get_context("fork").Pool(workers) as pool:
        # send arrays via lists as flint matrices have no pickle
        D = Counter()
        hits = []
        for v, z in pool.imap(
            one, [[[int(x) for x in r] for r in M.tolist()] for M in X]
        ):
            D += v
            hits.extend(z)
    assert sum(n for k, n in D.items() if k != "tested") == len(X) * len(L)
    print(P, R, H, dict(sorted(D.items(), key=lambda x: str(x[0]))), hits)
    return hits


def one(v):
    return row(v)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions are required")
    import sys
    from jets8 import jets
    from points8 import allpoints

    Q = json.load(open("octic.json"))["quadrics"]

    def read(p):
        pts = allpoints(p)
        return jets(p, pts, Q)

    P, R = 359, 401
    run(
        P,
        R,
        read(P),
        read(R),
        2 * 10**17,
        Q,
        int(sys.argv[1]) if len(sys.argv) > 1 else 1,
    )
