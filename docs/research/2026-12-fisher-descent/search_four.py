"""Bounded point search on the selected fourth-stage models."""

import json, sys
from pathlib import Path
from math import prod
from search import P, curved, leaves, intersect, box, search_box
import audit_search


def run(row, H):
    data, _, _, top, _ = json.loads(Path(f"lfour{row}_1.json").read_text())
    F, G = [curved(top[k]) for k in ["F", "G"]]
    # Keep the number of branches small. Omitting primes weakens the
    # pruning and cannot exclude a solution.
    preferred = {
        3: [10711, 181, 149, 23, 11, 709, 19709, 17],
        13: [21751, 2311, 2129, 13700201, 7, 5, 3],
        12: [203659, 251, 43, 29, 13, 401, 73],
        16: [2069, 11, 5981, 17, 23, 61, 89, 442271, 139],
    }
    lanes = []
    for p in preferred[row]:
        assert p in data["S"]
        options = list(leaves(F, G, p))
        assert options
        lanes.append((p, options))
    audit_search.max_height = H
    print(row, H, [p for p, _ in lanes], flush=True)
    counts = [0, 0, 0]

    def visit(V, j):
        m = box(V, H)
        if not any(m):
            counts[0] += 1
            return
        n = prod(2 * x + 1 for x in sorted(m)[:3])
        if n > 5000 and j < len(lanes):
            for t in lanes[j][1]:
                visit(intersect(V, t), j + 1)
            return
        if n > 300000 or max(m) > 100000:
            raise RuntimeError((row, n, m))
        counts[1] += 1
        counts[2] += n
        hits = list(search_box(V, F, G, m))
        if hits:
            print(row, hits, flush=True)
            raise RuntimeError("inspect points")
        assert not list(audit_search.verify_box(V, F, G, m))

    visit(P.matid(4), 0)
    print(row, "empty", counts, flush=True)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    for row in sys.argv[2:]:
        run(int(row), int(sys.argv[1]))
