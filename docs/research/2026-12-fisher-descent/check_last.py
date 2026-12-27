"""Check Fisher's seventh pairing on a numbered twist.

Run the earlier checks first. All finite and real direct witnesses are
verified again on this branch. At an active place both signs of the last
square root must give the same Hilbert symbol.
"""

import sys
from math import prod
from pathlib import Path

from check_four import hilbert, label, supported
from check_local import ETA
from check_seven import SIXTH, finite, get, pieces, read, real, representative, root, vp
from last_char import discriminant, verify
from last_geometry import companion


def local_factor(p, point, K, eta, R, I, d):
    X, w, v, ex, _, V, eV = point
    U, eU = pieces(R, X, w, v, ex, p)
    J, eJ = pieces(I, X, w, v, ex, p)
    Z = U * U - K * J * J
    eZ = min(eU + min(eU, vp(U, p)), vp(K, p) + eJ + min(eJ, vp(J, p)))
    Y = root(Z, p)
    eZ = min(eZ, vp(Y * Y - Z, p))
    assert eZ > 2 * vp(2 * Y, p), ("last root", p, eZ, vp(Y, p))
    e = min(eU, eZ - vp(2 * Y, p))
    signs = []
    for eps in (1, -1):
        A = U + eps * Y
        margin = min(e - vp(A, p), eV - vp(V, p))
        assert A and V and margin > 2 * vp(2, p), ("precision", p, margin)
        signs.append(hilbert(representative(A / (d * V)), eta, p))
    assert signs[0] == signs[1]
    return signs[0]


def at_infinity(o, T, wit, K, eta, R, I, d, scale):
    if eta > 0:
        assert real(o, T, wit) * scale > 0
        return 1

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
            if g.contains(0):
                return
            signs.append(1 if g > 0 else -1)
        assert signs[0] == signs[1]
        return signs[0]

    return real(o, T, wit, test)


def factors(e, o, T, witness, inf, scale, K, eta, R, I, d):
    S = e["S"]
    assert supported(scale * K * eta, S[1:]) and d > 0
    assert sorted(map(int, witness)) == S[1:]
    out = {0: at_infinity(o, T, inf, K, eta, R, I, d, scale)}
    for p in S[1:]:
        assert len(witness[str(p)]) == 3
        point = finite(o, T, witness[str(p)], p)
        _, _, _, _, U, V, _ = point
        assert label(U / (V * scale), p) == 0, ("direct witness", p)
        out[p] = local_factor(p, point, K, eta, R, I, d) if label(eta, p) else 1
    return out


def audit(i, path=Path(".")):
    e, o, l, r, T = get(i, path)
    K = discriminant(e)
    obj = companion(o, l, K, SIXTH[i])
    data = read(path / f"theta7_{i}.json")
    scale = r["scale"]
    assert data.get("scale", scale) == scale
    obj.check(data)
    b = obj.rebuild(data)
    R, I, d = verify(o, T, b, K, e["S"][1:], scale, obj, data)
    print("Norm index", obj.index(b), "primitive divisor", d, flush=True)
    wit = read(path / f"direct7_{i}.json")
    inf = read(path / f"real7_{i}.json")
    signs = factors(e, o, T, wit, inf, scale, K, ETA[i], R, I, d)
    from fractions import Fraction

    from check_quartic import verify as verify_point
    from search_eight import search

    center, q = verify_point(i, o, read(path / f"quartic_{i}.json"))
    for key, value in (("center", center), ("q", q)):
        assert tuple(map(Fraction, data[key])) == value
    result = search(e, o, T, wit, inf, scale, K, R, I, d, ETA[i])
    expected = read(path / f"eighth_{i}.json")
    result["offsets"] = {str(p): z for p, z in result["offsets"].items()}
    assert result == expected
    assert result["negative"] == [p for p, v in signs.items() if v < 0]
    ans = prod(signs.values())
    assert (ans == 1) == bool(result["options"])

    print(
        i,
        "Theta7",
        e["alpha"],
        ETA[i],
        "negative places",
        [p for p, s in signs.items() if s < 0],
        "product",
        ans,
        flush=True,
    )
    return signs


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    for i in sys.argv[1:]:
        audit(int(i))
