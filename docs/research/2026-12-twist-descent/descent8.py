"""Abstract 8-Selmer bounds over Q. Backend evidence, not marked coverings."""

from math import gcd, prod
from itertools import combinations
from cypari import pari as P


def curve(a):
    if len(a) != 5 or any(type(x) is not int for x in a):
        raise ValueError("give five integer Weierstrass coefficients")
    e = P.ellinit(list(a))
    if not len(e):
        raise ValueError("singular")
    return e


def two_part(m):
    return m & -m


def profile(e, ctx=None):
    """Ignore PARI's lower rank estimate, which can include parity."""
    obj = e.ellrankinit() if ctx is None else [ctx, e]
    _, upper, s, points = P.ellrank(obj)
    torsion = [two_part(int(x)) for x in e.elltors()[1] if int(x) % 2 == 0]
    c = len(P.ell2cover(obj))
    d1 = c - len(torsion)
    d2 = d1 - int(s)
    if (
        not 0 <= len(points) <= d2 <= d1
        or int(s) % 2
        or int(upper) != d2
        or not all(e.ellisoncurve(q) for q in points)
    ):
        raise ArithmeticError("inconsistent PARI evidence")
    return dict(
        model=list(map(str, e[:5])),
        torsion=torsion,
        sel2=c,
        pairing_rank=int(s),
        d1=d1,
        d2=d2,
        independent=len(points),
    )


def neighbors(e):
    # Complete the square, translate the kernel root to zero, quotient by it.
    roots = []
    for f in P.Pol([4, e[5], 2 * e[6], e[7]]).factor()[0]:
        if f.poldegree() == 1:
            roots.append(-f.polcoef(0) / f.polcoef(1))
    for t in sorted(roots, key=abs):
        a = 3 * t + e[5] / 4
        b = 3 * t * t + e[5] * t / 2 + e[6] / 2
        yield str(t), P.ellinit([0, -2 * a, 0, a * a - 4 * b, 0])


def conclude(base, witnesses):
    rows = [base] + [w["data"] for w in witnesses]
    lower = max(r["independent"] for r in rows)
    high = min(r["d2"] for r in rows)
    d = base["d2"]
    high -= (d - high) % 2
    low = lower + (d - lower) % 2
    if low > high:
        raise ArithmeticError("inconsistent isogeny bounds")
    out = dict(
        rank_bounds=[lower, high],
        d3_bounds=[low, high],
        status="unresolved",
        base=base,
        witnesses=witnesses,
    )
    if low == high:
        factors = [2] * base["pairing_rank"] + [4] * (d - high) + [8] * high
        out.update(
            status="exact_abstract",
            sel8=sorted(factors + [min(8, m) for m in base["torsion"]]),
        )
        if lower == high:
            out["sha2_primary"] = [2] * base["pairing_rank"] + [4] * (d - high)
    return out


def solve(a):
    e = curve(a)
    b = profile(e)
    witnesses = []
    out = conclude(b, witnesses)
    if out["status"] == "unresolved":
        for t, f in neighbors(e):
            witnesses.append(dict(root=t, data=profile(f)))
            out = conclude(b, witnesses)
            if out["status"] == "exact_abstract":
                break
    return out


def nullity(rows, mask):
    basis = {}
    for i, row in enumerate(rows):
        if mask >> i & 1:
            x = row & mask
            while x:
                j = x.bit_length() - 1
                if j not in basis:
                    basis[j] = x
                    break
                x ^= basis[j]
    return mask.bit_count() - len(basis)


def pair_graph(a, primes):
    """Even products of good transposition primes in one local square class."""
    e = curve(a)
    ctx = e.ellrankinit()
    if len(P.ell2cover(ctx)) or int(e[11]) == 0:
        raise ValueError("need trivial Selmer-2")
    if any(int(m) % 2 == 0 for m in e.elltors()[1]):
        raise ArithmeticError("unexpected rational 2-torsion")
    ps = list(primes)
    if (
        len(ps) < 2
        or any(type(p) is not int or p <= 2 or not P(p).isprime() for p in ps)
        or len(set(ps)) != len(ps)
    ):
        raise ValueError("need distinct odd primes")
    disc = int(e[11])
    bad = [int(l) for l in P(abs(disc)).factor()[0] if int(l) != 2]
    for p in ps:
        if gcd(p, disc) != 1 or pow(disc, (p - 1) // 2, p) != p - 1:
            raise ValueError("not a good transposition prime")
        if p % 8 != ps[0] % 8 or any(pow(p * ps[0], (l - 1) // 2, l) != 1 for l in bad):
            raise ValueError("pair product not locally square")
    rows = [0] * len(ps)
    for i, j in combinations(range(len(ps)), 2):
        f = e.elltwist(ps[i] * ps[j])
        dim = len(P.ell2cover([ctx, f]))
        if dim not in (0, 2):
            raise ArithmeticError("invalid pair dimension")
        if dim == 0:
            rows[i] |= 1 << j
            rows[j] |= 1 << i
    return dict(model=list(a), primes=ps, rows=rows)


def query(graph, mask):
    ps = graph["primes"]
    if type(mask) is not int or not 0 <= mask < 1 << len(ps) or mask.bit_count() % 2:
        raise ValueError("need an even subset")
    d = prod(p for i, p in enumerate(ps) if mask >> i & 1)
    c = nullity(graph["rows"], mask)
    return dict(twist=d, sel2=c, sel8=[] if not c else None)


def replay(a, result):
    # Never trust model/parameters from an untrusted certificate.
    import json

    def encode(x):
        return json.dumps(x, sort_keys=True, allow_nan=False)

    return encode(solve(a)) == encode(result)


if __name__ == "__main__":
    import sys, json

    print(json.dumps(solve(list(map(int, sys.argv[1:]))), indent=2))
