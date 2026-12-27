"""Verify direct local lifts through the eighth covering.

For each eighth class t, the C7 coordinates have to satisfy
  (d V t X^2 - U)^2 = U^2 - K J^2.
The signs below refer to d V t X^2 - U.  They need not agree for
different classes t.  At 43 on row 12 use the other choice of v on C6.
All positive results are from Hensel or real interval checks on these
specific coordinates, independent of the local Kummer coset computation.
"""

import sys
from pathlib import Path

from check_last import (
    SIXTH,
    companion,
    discriminant,
    finite,
    get,
    label,
    pieces,
    read,
    real,
    root,
    verify,
    vp,
)


def direct_local(point, p, K, R, I, d, classes):
    X, w, v, ex, _, V, eV = point
    U, eU = pieces(R, X, w, v, ex, p)
    J, eJ = pieces(I, X, w, v, ex, p)
    z = U * U - K * J * J
    ez = min(eU + min(vp(U, p), eU), vp(K, p) + eJ + min(vp(J, p), eJ))
    y = root(z, p, 160)
    ez = min(ez, vp(z - y * y, p))
    assert y and ez > 2 * vp(2 * y, p)
    # A root exists within p^(ez-v_p(2y)) of y.  Thus both signs can be
    # tested on that same C7 point even when U and y nearly cancel.
    en = min(eU, ez - vp(2 * y, p))
    choices = {}
    for sign in (1, -1):
        N = U + sign * y
        if N and min(en - vp(N, p), eV - vp(V, p)) > 2 * vp(2, p):
            for t in classes:
                if label(N / (d * V * t), p) == 0:
                    choices[t] = sign
    assert all(t in choices for t in classes), ("missing lift", p, choices)
    return [choices[t] for t in classes]


def direct(i, e, o, T, witness, inf, scale, K, R, I, d, classes):
    assert classes and d > 0
    S = e["S"]
    assert sorted(map(int, witness)) == S[1:]
    out = {}
    for p in S[1:]:
        X, w, v = witness[str(p)]
        if (i, p) == (12, 43):
            v = [-v[0], v[1]]
        point = finite(o, T, [X, w, v], p)
        _, _, _, _, A, V, _ = point
        assert label(A / (V * scale), p) == 0, ("seventh", p)
        out[p] = direct_local(point, p, K, R, I, d, classes)

    def arch(piece, cv, A, V):
        assert A * V * scale > 0
        U, J = piece(R), piece(I)
        z = U * U - K * J * J
        if not z > 0:
            return
        y = z.sqrt()
        choices = {}
        for sign in (1, -1):
            for t in classes:
                if (U + sign * y) * V * t > 0:
                    choices[t] = sign
        if all(t in choices for t in classes):
            return [choices[t] for t in classes]

    out[0] = real(o, T, inf, arch)
    assert all(len(out[p]) == len(classes) for p in S)
    print(i, "direct lifts", classes, "places", len(S), flush=True)
    return out


def run(i, path=Path(".")):
    e, o, l, r, T = get(i, path)
    K = discriminant(e)
    obj = companion(o, l, K, SIXTH[i])
    data = read(path / f"theta7_{i}.json")
    scale = r["scale"]
    assert scale == data["scale"]
    obj.check(data)
    b = obj.rebuild(data)
    R, I, d = verify(o, T, b, K, e["S"][1:], scale, obj, data)
    witness = read(path / f"direct7_{i}.json")
    inf = read(path / f"real7_{i}.json")
    classes = read(path / f"eighth_{i}.json")["options"]
    return direct(i, e, o, T, witness, inf, scale, K, R, I, d, classes)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    for i in sys.argv[1:]:
        print(run(int(i)))
