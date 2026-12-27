"""Audit group and fibre counts from the eighth-stage certificates.

Run after FOUR.md. Pass --replay to repeat the theta7 and direct-local
checks here too. The calculation treats both possible ninth signs.
"""

import json
import sys
from itertools import combinations_with_replacement
from math import prod
from pathlib import Path

import projections as pr
from check_four import local_classes, square
from eta_lift import INPUT
from eta_lift import verify as verify_eta


def read(path):
    return json.loads(path.read_text())


def groups(images):
    """Enumerate possible elementary divisors using order and inclusions."""
    rank = images[0]
    candidates = {(1,) * rank}
    size = 1 << rank
    for j, dj in enumerate(images[1:], 2):
        size *= 1 << (dj - 1)
        new = set()
        for typ in combinations_with_replacement(range(1, j + 1), rank):
            if 1 << sum(typ) != size:
                continue
            if typ.count(j) != dj - 1 or typ[0] != 1:
                continue
            # Remove one split torsion factor. The preceding quotient
            # embeds, so its sorted elementary exponents fit termwise.
            if any(
                all(a <= b for a, b in zip(old[1:], typ[1:], strict=True))
                for old in candidates
            ):
                new.add(typ)
        assert new
        candidates = new
    assert len(candidates) == 1
    result = tuple(1 << a for a in candidates.pop())
    assert prod(result) == size
    return result


def deductions(i, n):
    # n=dim U1. U2=...=U9 has dimension three and Vj dimension one.
    m4 = groups([3] * 4)
    g5 = groups([n, 3, 3, 3, 3])
    assert m4 == (2, 16, 16) and g5 == (2,) * (n - 2) + (32, 32)
    ninth_scales = 1 << n
    n9_per_8 = ninth_scales // 2
    n9 = prod(m4) * n9_per_8
    assert n9 == prod(g5)
    print(i, "Sel16(F)", m4, "Sel32(G) and N9", g5, "order", n9)
    print(i, "ninth scales", ninth_scales, "classes per eighth", n9_per_8)
    for sign, d5 in [(-1, 1), (1, 3)]:
        f5 = groups([3, 3, 3, 3, d5])
        assert f5 == ((2, 16, 16) if sign < 0 else (2, 32, 32))
        # V1 is torsion, hence U11 = U10 and d6(G) = d5(F).
        g6 = groups([n, 3, 3, 3, 3, d5])
        assert g6 == ((2,) * (n - 2) + (64, 64) if sign > 0 else g5)
        # Route 1. Kernel of M5 -> M4 is Sel2(F) modulo torsion.
        k = 2 ** (3 - 1)
        eight_reached = prod(f5) // k
        # Route 2. U10 controls which initial fibres are reached.
        eight_per_initial = prod(m4) // (1 << 3)
        assert eight_reached == eight_per_initial * (1 << d5)
        # The affine theta1 conditions have 2^3 solutions in U1
        # over each reached eighth class. The boundary has size two.
        ninth_reached = eight_reached * (2**3 // 2)
        # M5 -> N9 is injective, giving a third count.
        assert ninth_reached == prod(f5)
        print(
            i,
            "if sign",
            sign,
            "Sel32(F)",
            f5,
            "Sel64(G)",
            g6,
            "eighth classes reached",
            eight_reached,
            "ninth classes lifting to the tenth",
            ninth_reached,
        )


def audit(i, path=Path("."), replay=False):
    e = read(path / f"lfour{i}_1.json")[0]
    E = read(path / f"eighth_{i}.json")
    d, eta, *_ = INPUT[i]
    A, B, S = e["A"], e["B"], e["S"]
    C = A * A - 4 * B
    assert not square(B) and not square(C) and square(C * d)
    assert eta == pr.ETA[i] and e["alpha"] == pr.ALPHA[i]
    verify_eta(i, path)
    U, V, _ = local_classes(A, B, S, {p: 1 for p in S})
    n = pr.dimension(U)
    assert n in (5, 7) and U == pr.subgroup(E["basis"]) and V == {1, d}
    # Independently recheck 2-Selmer first projections on both curves.
    a, b, _ = read(path / "curves10.json")[i - 1]
    a0, b0 = pr.model([1, 0, 0, a, b])
    assert pr.sf(a0 * a0 - 4 * b0) == d
    a, b = a0 * d, b0 * d * d
    assert A * A * b == B * a * a and square(A * a)
    f, u, u2 = pr.selmer(a, b)
    g, v, v2 = pr.selmer(-2 * a, a * a - 4 * b)
    assert (u, v, v2) == (U, V, V)
    assert f == 3 and g == n
    assert u2 == pr.subgroup([pr.sf(B), e["alpha"], eta]) and len(u2) == 8
    x, y = E["options"]
    assert x != y and square(x * y * C) and pr.sf(x * y) == d
    assert not E["target"] and len(E["negative"]) % 2 == 0
    if replay:
        from check_last import audit as verify_last
        from direct_eight import run

        assert prod(verify_last(i, path).values()) == 1
        assert len(run(i, path)) == len(S)
    deductions(i, n)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    pr.pari.allocatemem(320000000, silent=True)
    pr.pari.setrand(1)
    for i in INPUT:
        audit(i, replay="--replay" in sys.argv[1:])
