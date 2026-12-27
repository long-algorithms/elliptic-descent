"""Check the boxes by eliminating one variable with a modular resultant.
Shares the lattice construction with search.py. Escalate every modular survivor.
"""

import sys
from functools import lru_cache
from multiprocessing import Pool

import numpy as np

import search


@lru_cache(maxsize=80)
def grid(a, b, c):
    x, y, z = np.indices((2 * a + 1, 2 * b + 1, 2 * c + 1), dtype=np.int64).reshape(
        3, -1
    )
    return np.array([x - a, y - b, z - c])


def verify_box(V, F, G, m):
    # Check the adjugate bounds independently before projecting.
    Z = V.matadjoint().python()
    D = abs(int(V.matdet()))
    H = max_height
    for i, r in enumerate(Z):
        assert D * (m[i] + 1) > H * sum(map(abs, r))
    order = sorted(range(4), key=lambda i: -m[i])
    U = search.P.matconcat([V[i] for i in order])
    a, b, c, d = [m[i] for i in order]
    P = 1000003
    B = grid(b, c, d)
    assert max(m) < P

    def pol(Q):
        A = (2 * U.mattranspose() * Q * U).python()
        T = np.array([[int(z) % P for z in r] for r in A], dtype=np.int64)
        v = T[0, 0]
        w = (2 * T[0, 1:] @ B) % P
        y = np.sum(((T[1:, 1:] @ B) % P) * B, axis=0) % P
        return v, w, y

    u, v, w = pol(F)
    r, s, t = pol(G)
    res = (
        ((u * t - r * w) % P) ** 2 - ((u * s - r * v) % P) * ((v * t - w * s) % P)
    ) % P
    assert (
        u
        or r
        or (U[0].mattranspose() * F * U[0])[0]
        or (U[0].mattranspose() * G * U[0])[0]
    )
    for j in np.flatnonzero(res == 0):
        y, z, h = map(int, B[:, j])
        if y == z == h == 0:
            continue
        for x in range(-a, a + 1):
            X = U * search.P([x, y, z, h]).Col()
            if not (X.mattranspose() * F * X)[0] and not (X.mattranspose() * G * X)[0]:
                yield X.python()


def run(entry):
    global max_height
    max_height = entry[0]
    return search.run(entry, verify_box)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions are required")
    with Pool(int(sys.argv[1]) if len(sys.argv) > 1 else 2) as pool:
        for item in pool.imap(run, search.entries(10**16)):
            print(*item, flush=True)
