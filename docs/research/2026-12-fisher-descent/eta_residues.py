"""Reduce the two sixth-stage towers and check their projected residue sets."""

import json
from math import prod
from pathlib import Path
from itertools import combinations_with_replacement

from check_five import reconstruct
from jet_search import value
from reduction_group import finite, image
from marked_search import residue_rows

PRIMES = {12: [17, 37, 53, 67, 83], 16: [19, 41, 79, 83, 97]}


def reduce_at(data, p):
    o = data["model"]
    ks = data["scales"]
    forms = [o["F"], o["G"]]
    m = o["m"]
    assert all(n % p for n in [m, *ks])
    ev, od, c = reconstruct(o)

    def red(q):
        return [int(a.numerator) * pow(int(a.denominator), -1, p) % p for a in q]

    ev, od = map(red, (ev, od))

    def apply(coeff, x, d):
        return (
            sum(
                a * prod(row)
                for a, row in zip(
                    coeff, combinations_with_replacement(x, d), strict=True
                )
            )
            % p
        )

    roots = {j * j % p: j for j in range(p)}
    B = list(finite(forms, p))
    masks = [set(), set()]
    ambiguous = set()
    for x in B:
        w = roots.get(value(o["f"], x) * pow(m, -1, p) % p)
        if w is None:
            continue
        if not w:
            ambiguous.add(x)
            continue
        for y in [w, -w]:
            g = (apply(ev, x, 4) + y * apply(od, x, 3)) % p
            if not g:
                ambiguous.add(x)
                continue
            for k, mask in zip(ks, masks, strict=True):
                if g * k % p in roots:
                    mask.add(x)
    assert masks[0] and masks[1]
    for mask in masks:
        img = set(image(forms, p, B, min(mask), power=1))
        assert mask <= img <= mask | ambiguous
        mask.update(img)

    return [sorted(S) for S in masks]


FIBRE_PRIMES = {12: [31, 67, 71, 103], 16: [31, 41, 83, 113]}


def inputs(i, full):
    from check_eta6 import verify_fibre, verify, verify_six

    verify(i)
    prior = json.loads(Path(f"eta5_{i}.json").read_text())[0]
    if full:
        docs = verify_fibre(i)
    else:
        docs = [json.loads(Path(f"eta6_{i}.json").read_text())]
        verify_six(i, docs[0])
    primes = (FIBRE_PRIMES if full else PRIMES)[i]
    assert not set(primes).intersection(prior["S"]) and len(set(primes)) == len(primes)
    forms = [docs[0]["model"][s] for s in ("F", "G")]
    M = prod(primes) ** 3
    A, B = prior["A"], prior["B"]
    groups = {}
    for j, data in enumerate(docs):
        masks = []
        for p in primes:
            left, right = reduce_at(data, p)
            assert all(p % t for t in range(2, p))

            def chi(x):
                return (pow(x, (p - 1) // 2, p) + 1) % p - 1

            size = p + 1 + sum(chi(x * (x * x + A * x + B)) for x in range(p))
            kernel = 3 + chi(A * A - 4 * B)
            assert left == right and len(left) * kernel == size
            masks.append(tuple(left))
        groups.setdefault(tuple(masks), []).append(j)
    print("residue products", i, list(groups.values()), flush=True)
    return (
        forms,
        M,
        [
            [
                [residue_rows(forms, p, X) * (M // p**3) for X in row]
                for p, row in zip(primes, masks, strict=True)
            ]
            for masks in groups
        ],
    )


def run(i, full=True):
    from marked_search import candidates, intersection, product

    forms, M, groups = inputs(i, full)
    H = ({12: 5 * 10**10, 16: 4 * 10**10} if full else {12: 2 * 10**12, 16: 10**13})[i]
    seen = primitive = first = 0
    found = set()
    for choices in groups:
        for r in product(*choices):
            seen += 1
            L, G = intersection(r, M)
            for w in candidates(L, G, H, True):
                primitive += 1
                if not value(forms[0], w):
                    first += 1
                    if not value(forms[1], w):
                        found.add(tuple(w))
                        print("fourth point", w, flush=True)
    assert seen == sum(prod(map(len, choices)) for choices in groups)
    print(i, H, seen, primitive, first, sorted(found))


if __name__ == "__main__":
    import argparse

    if not __debug__:
        raise RuntimeError("enable assertions")
    parser = argparse.ArgumentParser()
    parser.add_argument("row", choices=(12, 16), type=int)
    parser.add_argument("--first", action="store_true")
    args = parser.parse_args()
    run(args.row, not args.first)
