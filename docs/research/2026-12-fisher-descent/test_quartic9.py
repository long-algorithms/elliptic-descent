"""Mutations of the quartic rank, product and linear-square certificates."""

import sys
from pathlib import Path

from quartic9 import setup, smooth, square, veronese


def reject(op, *args):
    try:
        op(*args)
    except AssertionError:
        return
    raise AssertionError(("corrupt input accepted", op.__name__))


def mutations(i, j, src=Path("."), path=Path(".")):
    S, F, target, M, P, H, J = setup(i, j, src, path / f"pair9_{i}_{j}.json")
    # Perturb one coefficient of a quadric whose column is nonzero.
    changed = [r.copy() for r in F]
    col = next(k for k, u in enumerate(S) if any(u))
    changed[0][col] += 1
    reject(smooth, S, changed)
    # Rescale a base coordinate. The kernel and pencil are unchanged.
    changed = [row.copy() for row in S]
    for row in changed:
        row[0] *= 2
    smooth(changed, F)
    reject(veronese, changed, M, P, H, J, j)
    # Doubling keeps the rank-one conic but destroys its square over L,
    # since 2 is a nonsquare in each of the four quadratic fields.
    reject(square, S, F, [2 * x for x in target])
    print(i, j, "rejected quadric, coordinate and scalar mutations", flush=True)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    for i in map(int, sys.argv[1:] or [12, 16]):
        for j in (0, 1):
            mutations(i, j)
