"""Rebuild finite witnesses for the selected 8-covering."""

from itertools import product

from sympy.ntheory.residue_ntheory import sqrt_mod

from audit8 import I3, Q, S, cons, hensel, ij4, issq, json, value, vp
from quadratic_descent import label
from witnesses import P, curved, evalq, leaves, lift, residual, smooth, step


def special(o, p):
    f, g = curved(o["F"]), curved(o["G"])

    def paths(a, b, V, d):
        for v in residual(a, b, p):
            if smooth(a, b, v, p):
                z = P(v).Col()

                def rec(z, i):
                    if i == 4:
                        yield z
                        return
                    for h in product(range(p), repeat=4):
                        x = z + (p**i) * P(h).Col()
                        if all(
                            int((x.mattranspose() * q * x)[0]) % (p ** (i + 1)) == 0
                            for q in (a, b)
                        ):
                            yield from rec(x, i + 1)

                for y in rec(z, 1):
                    x = V * lift(a, b, y.python(), p, 60)
                    x /= P(p) ** int(x.content().valuation(p))
                    h = evalq(o["f"], x.python())
                    if h and label(h * o["m"], p) == 0:
                        yield x.python()
            elif d:
                j = v.index(1)
                T = P.matconcat(
                    [P(v).Col() if i == j else p * P.matid(4)[i] for i in range(4)]
                )
                if int((V * T).content()) % p:
                    yield from paths(*step(a, b, T), V * T, d - 1)

    yield from paths(f, g, P.matid(4), 6)


def candidates(o, p):
    if p == 2:
        yield from special(o, p)
        return
    A, B = curved(o["F"]), curved(o["G"])
    for V in leaves(A, B, p) if p in [23, 31, 163, 2801, 5059] else [P.matid(4)]:
        a, b = step(A, B, V)
        for v in residual(a, b, p, True):
            x = V * lift(a, b, v, p, 60)
            x = (x / (p ** int(x.content().valuation(p)))).python()
            if label(evalq(o["f"], x) * o["m"], p):
                continue
            yield x


def find(o, p, ev, od):
    for x in candidates(o, p):
        R = Q(evalq(o["f"], x), o["m"])
        a1 = value(x, ev, ij4)
        b1 = value(x, od, I3)
        e = vp(R, p) // 2
        T = R / Q(p) ** (2 * e)
        r = sqrt_mod(T.numerator * pow(T.denominator, -1, p**50) % p**50, p**50)
        for w in (Q(p) ** e * r, -(Q(p) ** e) * r):
            if issq((a1 + w * b1) / 10230, p):
                return [x, [w.numerator, w.denominator]]
    raise ArithmeticError(p)


if __name__ == "__main__":
    o = json.load(open("cover8.json"))
    ev, od, c = cons(o)
    ev = [x / c for x in ev]
    od = [x / c for x in od]
    if not __debug__:
        raise RuntimeError("Assertions are required")
    obj = {}
    for p in S:
        print("find", p, flush=True)
        obj[str(p)] = find(o, p, ev, od)
    hensel(o, obj, ev, od, 10230)
    with open("rebuilt-places8.json", "w") as f:
        json.dump(obj, f)
