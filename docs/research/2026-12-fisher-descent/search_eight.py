"""Test all eighth-step squareclasses and find possible changes of seventh scale.

Uses the C7 witnesses, the quartic pushout and rational norm certificate
from check_last. A first-pairing correction is a candidate change of scale.
The covering and its local points have to be recomputed after this change.
"""

import json
import sys
from fractions import Fraction as Q
from pathlib import Path

from check_last import (
    ETA,
    SIXTH,
    companion,
    discriminant,
    finite,
    get,
    hilbert,
    label,
    pieces,
    read,
    real,
    representative,
    root,
    supported,
    verify,
    vp,
)
from descent import assign, image, sf
from firstpairs import basis, pair


def finite_values(point, p, K, R, I, d):
    X, w, v, ex, _, V, eV = point
    U, eU = pieces(R, X, w, v, ex, p)
    J, eJ = pieces(I, X, w, v, ex, p)
    Z = U * U - K * J * J
    eZ = min(eU + min(eU, vp(U, p)), vp(K, p) + eJ + min(eJ, vp(J, p)))
    Y = root(Z, p, 160)
    eZ = min(eZ, vp(Y * Y - Z, p))
    assert eZ > 2 * vp(2 * Y, p)
    e = min(eU, eZ - vp(2 * Y, p))
    result = []
    for sign in [1, -1]:
        T = U + sign * Y
        if T and V and min(e - vp(T, p), eV - vp(V, p)) > 2 * vp(2, p):
            result.append(representative(T / (d * V)))
    assert result
    return result


def infinity(o, T, wit, K, R, I, d, scale):
    def test(piece, cv, A, V):
        assert A * V * scale > 0
        U, J = piece(R), piece(I)
        Z = U * U - K * J * J
        if not Z > 0:
            return
        Y = Z.sqrt()
        signs = []
        for eps in [1, -1]:
            g = (U + eps * Y) / (cv(d) * V)
            if not g.contains(0):
                signs.append(1 if g > 0 else -1)
        if signs:
            return signs

    return real(o, T, wit, test)


def search(e, o, T, witness, inf, scale, K, R, I, d, eta):
    S = e["S"]
    A, B = e["A"], e["B"]
    assert supported(scale * K * eta, S[1:]) and d > 0
    assert sorted(map(int, witness)) == S[1:]
    groups = {p: image(-2 * A, A * A - 4 * B, p) for p in S}
    opposite = {p: image(A, B, p) for p in S}
    U = assign(S, opposite, {p: 0 for p in S})
    ys = basis(U)
    values = {0: infinity(o, T, inf, K, R, I, d, scale)}
    for p in S[1:]:
        point = finite(o, T, witness[str(p)], p)
        _, _, _, _, u, v, _ = point
        assert label(u / (v * scale), p) == 0
        values[p] = finite_values(point, p, K, R, I, d)
    for p, vs in values.items():
        assert all(label(Q(x * vs[0]), p) in groups[p] for x in vs)
    vals = {p: x[0] for p, x in values.items()}
    offsets = {p: label(Q(x), p) for p, x in vals.items()}
    options = assign(S, groups, offsets)
    # Second computation with the independent local Kummer image and
    # exhaustive signed squarefree search in check_four.
    from check_four import local_classes

    W, V, lifted = local_classes(-2 * A, A * A - 4 * B, S, vals)
    assert set(options) == lifted and set(U) == V
    assert not options or len(options) == len(W)

    def char(vals):
        return sum(
            (sum(hilbert(vals[p], y, p) < 0 for p in S) % 2) << j
            for j, y in enumerate(ys)
        )

    target = char(vals)
    neg = [p for p in S if hilbert(vals[p], eta, p) < 0]
    print(
        "seventh scale",
        scale,
        "basis",
        ys,
        "target",
        target,
        "negative",
        neg,
        "eighth options",
        options,
        flush=True,
    )
    assert bool(options) == (not target)
    out = {
        "offsets": offsets,
        "options": options,
        "basis": ys,
        "target": target,
        "negative": neg,
    }
    if not target or len(neg) % 2:
        return out
    table = {1: 0}
    M = []
    for j, u in enumerate(ys):
        h = char(pair(A, B, S, u))
        assert not (h >> j) & 1 and all(
            (h >> k) & 1 == (v >> j) & 1 for k, v in enumerate(M)
        )
        M.append(h)
        table.update({sf(u * r): v ^ h for r, v in table.items()})
    switches = sorted(
        [(sf(scale * r), r) for r, v in table.items() if v == target],
        key=lambda z: abs(z[0]),
    )
    print("possible seventh scale changes", switches, flush=True)
    out.update(corrections=switches)
    return out


def run(i, path):
    e, o, l, r, T = get(i, path)
    K = discriminant(e)
    obj = companion(o, l, K, SIXTH[i])
    data = read(path / f"theta7_{i}.json")
    scale = r.get("scale", data.get("scale"))
    assert scale and data.get("scale", scale) == scale
    obj.check(data)
    b = obj.rebuild(data)
    R, I, d = verify(o, T, b, K, e["S"][1:], scale, obj, data)
    wit = read(path / f"direct7_{i}.json")
    inf = read(path / f"real7_{i}.json")
    return search(e, o, T, wit, inf, scale, K, R, I, d, ETA[i])


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    i = int(sys.argv[1])
    out = run(i, Path(sys.argv[2]) if len(sys.argv) > 2 else Path("."))
    Path(f"eighth_{i}.json").write_text(json.dumps(out))
