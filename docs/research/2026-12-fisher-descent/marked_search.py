"""Intersect local jet lattices for the projection of a marked 32-cover."""

from jet_search import Z, prod, product, jet, reorder, candidates, value
from reduction_group import finite, image, chart
import argparse, json
from pathlib import Path
from math import isqrt


def residue_rows(forms, p, X):
    order = chart(forms, p, X)
    r, s, j, k = order
    f, g = [reorder(z, order) for z in forms]
    L, J = jet(f, g, p, p, X[s], X[j], X[k])
    # Return to the common coordinate order. The first three rows of J
    # generate the local restrictions together with p^3 times the identity.
    return Z([[row[order.index(i)] for i in range(4)] for row in J.tolist()[:3]])


def local_data(i, idx):
    forms = json.loads(Path(f"small{i}.json").read_text())["forms"]
    sources = json.loads(Path(f"seeds{i}.json").read_text())
    E = json.loads(Path(f"lfour{i}_1.json").read_text())[0]
    primes = list(map(int, sources))
    assert len(primes) == len(set(primes)) and primes
    M = prod(primes) ** 3
    choices = []
    sizes = []
    for p in primes:
        assert p > 2 and all(p % d for d in range(2, isqrt(p) + 1)) and p not in E["S"]
        O = tuple(sources[str(p)][idx][0])
        B = list(finite(forms, p))
        selected = image(forms, p, B, O)
        sizes.append([p, len(B), len(selected)])
        choices.append([residue_rows(forms, p, X) * (M // p**3) for X in selected])
    return forms, M, choices, sizes


def intersection(local, M):
    A = sum(local, Z(3, 4))
    G = Z(A.tolist() + [[M * int(i == j) for i in range(4)] for j in range(4)])
    L = Z(G.hnf().tolist()[:4])
    assert abs(L.det()) % (M**2) == 0
    return L, G


def run(i, idx, H, limit=None):
    forms, M, choices, sizes = local_data(i, idx)
    print(i, idx, H, M, sizes, flush=True)
    n = tested = first = 0
    points = set()
    for r in product(*choices):
        n += 1
        L, G = intersection(r, M)
        for w in candidates(L, G, H, True):
            tested += 1
            if value(forms[0], w):
                continue
            first += 1
            if not value(forms[1], w):
                points.add(tuple(w))
                print("point", w, flush=True)
        if limit and n >= limit:
            break
    assert limit or n == prod(len(a) for a in choices)
    print(
        json.dumps(
            dict(
                row=i,
                index=idx,
                height=H,
                discs=n,
                primitive=tested,
                first=first,
                points=sorted(points),
            )
        )
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    ap = argparse.ArgumentParser()
    ap.add_argument("row", type=int, choices=(12, 16))
    ap.add_argument("index", type=int, choices=range(4))
    ap.add_argument("--height", type=int)
    ap.add_argument("--limit", type=int)
    args = ap.parse_args()
    run(
        args.row,
        args.index,
        args.height or (3 if args.row == 12 else 2) * 10**20,
        args.limit,
    )
