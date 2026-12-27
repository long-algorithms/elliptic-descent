"""Local inputs for the unresolved seventh pairing. No eighth pushout is assumed."""

from local7 import adic, terms, root, Fr as Q
from audit8 import issq, value, ij4, ij, I3, S
from audit7 import load


def get():
    o, l, r = map(load, ("cover8.json", "comp7.json", "lift7.json"))
    a, b, s = r["mu"]
    places = [p for p in S if not issq(Q(1365), p)]
    assert places == [2, 3, 5, 7, 13]
    return o, terms(o, l, r, (int(a), int(b), Q(s))), r["scale"], places


def tryx(x, p, o, T, scale):
    f = Q(value(x, o["f"], ij), o["m"])
    if not issq(f, p):
        return
    w = root(f, p, 70)
    for h in (w, -w):
        z = value(x, T[0], ij4) + h * value(x, T[1], I3)
        if not issq(z, p):
            continue
        for sign in (1, -1):
            try:
                y = adic(x, h, p, o, T, sign)
            except AssertionError:
                continue
            if issq(y / scale, p):
                return x, [h.numerator, h.denominator], sign


def charts(o, p):
    from witnesses import curved, residual, smooth, lift, step, P

    def traverse(f, g, V, d):
        for v in residual(f, g, p):
            j = v.index(1)
            if smooth(f, g, v, p):
                x = V * lift(f, g, v, p, 75)
                yield x.python()
                if p != 2:
                    continue
            if d > 0:
                U = P.matconcat(
                    [P(v).Col() if i == j else P.matid(4)[i] * p for i in range(4)]
                )
                if int((V * U).content()) % p:
                    yield from traverse(*step(f, g, U), V * U, d - 1)

    for d in range(6):
        yield from traverse(curved(o["F"]), curved(o["G"]), P.matid(4), d)


def find(p):
    o, T, scale, places = get()
    for i, x in enumerate(charts(o, p)):
        w = tryx(x, p, o, T, scale)
        if w:
            print("found", p, i, flush=True)
            return w
    print("no point", p, flush=True)


def rebuild():
    o, T, scale, places = get()
    old = load("places8.json")
    out = {}
    for p in S:
        if p in places:
            x, w, sign = find(p)
        else:
            x, w, sign = tryx(old[str(p)][0], p, o, T, scale)
        out[str(p)] = [x, w, sign]
    return out


def verify():
    o, T, scale, places = get()
    c = load("direct7.json")
    assert sorted(map(int, c)) == S
    for p in S:
        x, w, sign = c[str(p)]
        assert any(u % p for u in x)
        r = adic(x, Q(*w), p, o, T, sign) / scale
        assert issq(r, p)
    print("Direct local points verified on the seventh curve at all 12 primes")


def local_sign(p, q):
    # (q,1365)_p. q must be a nonzero rational representative.
    from audit8 import vp

    q = Q(q)
    if p not in (2, 3, 5, 7, 13) or not q:
        raise ValueError(
            "Expected a nonzero local input and one of the five active primes"
        )
    e = vp(q, p)
    if p == 2:
        return -1 if e % 2 else 1
    a = q / Q(p) ** e
    leg = pow(a.numerator * pow(a.denominator, -1, p), (p - 1) // 2, p)
    return (-1 if leg != 1 else 1) * (-1 if p == 5 and e % 2 else 1)


def sign_check():
    from cypari import pari

    o, T, scale, places = get()
    for p in S:
        units = (
            (1, 3, 5, 7)
            if p == 2
            else (1, next(u for u in range(2, p) if pow(u, (p - 1) // 2, p) != 1))
        )
        for u in units:
            for a in (u, p * u):
                assert (local_sign(p, a) if p in places else 1) == int(
                    pari.hilbert(a, 1365, p)
                )
    print("Checked Hilbert factors against PARI over each local squareclass")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    import sys

    verify()
    if "--rebuild" in sys.argv:
        assert rebuild() == load("direct7.json")
        sign_check()
