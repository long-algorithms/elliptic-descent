"""Odd isogeny rank bounds on quadratic twists. Use cypari2, assertions on."""

from math import isqrt
import json
from pathlib import Path
from cypari2 import Pari

gp = Pari()
gp.allocatemem(2**29, silent=True)


def inspect(model, d, ell):
    """The input curve must have a rational point of order ell.
    Return support, zero local images away from ell and a dual Selmer bound.
    """
    if not __debug__:
        raise RuntimeError("enable assertions")
    assert gp.isprime(ell) and ell >= 3 and d != 0
    assert gp.issquarefree(d) and d != 1 and (ell, d) != (3, -3)
    D = d if d % 4 == 1 else 4 * d
    e = gp.ellinit(model)
    tors = gp.elltors(e)
    q = gp.ellmul(e, tors[2][0], int(tors[1][0]) // ell)
    assert gp.ellorder(e, q) == ell
    target, (f, g, h) = gp.ellisogeny(e, q)
    assert f.poldegree() == ell and 2 * h.poldegree() == ell - 1
    assert f.pollead() == h.pollead() ** 2
    b = gp.ellinit(target)
    curves = []
    scales = []
    for c in [e, b]:
        twist = gp.ellinit(gp.elltwist(c, D))
        assert twist[9] == D**2 * c[9] and twist[10] == D**3 * c[10]
        minimal = gp.ellminimalmodel(twist)
        scales.append(int(gp.valuation(twist[11] / minimal[11], ell)))
        curves.append(minimal)
    t, rem = divmod(scales[1] - scales[0], 12)
    assert rem == 0 and t in (0, 1)
    x, y = map(gp.ellglobalred, curves)
    assert x[0] == y[0] and x[3] == y[3]
    delta = int(gp.valuation(x[2] / y[2], ell)) + int(d > 0) - t
    support = []
    tests = []
    local = []
    for p in sorted(set(map(int, x[3][0])) | {ell}):
        split = int(gp.kronecker(D, p))
        a, c = [int(gp.elllocalred(E, p)[3]) for E in curves]
        local.append((p, split, a, c))
        if p == ell:
            if split == 1:
                support.append(p)
            continue
        fixed = (p * split) % ell == 1
        dim = int(gp.valuation(gp(a) / c, ell)) + int(fixed)
        assert dim >= 0
        if split == 1 and dim:
            support.append(p)
        if not dim and fixed:
            tests.append(p)
    k = gp.bnfinit(gp("x^2") - d, 1)
    if gp.bnfcertify(k) != 1:
        raise ValueError("class group certification failed")
    cyc = list(map(int, k.bnf_get_cyc()))
    ambient = len(support) + int(d > 0) + sum(x % ell == 0 for x in cyc)
    assert ambient >= delta
    return dict(
        ell=ell,
        d=d,
        cyclic=cyc,
        t=t,
        delta=delta,
        support=support,
        tests=tests,
        ambient=ambient,
        local=local,
    )


def pell_residue(d, p, root):
    """Evaluate a Pell unit modulo p without expanding its coefficients."""
    b = isqrt(d)
    assert d > b * b and (root * root - d) % p == 0
    a, m, t = b, 0, 1
    x, y = 1, root
    k = 0
    while True:
        k += 1
        x, y = (a * x + y) % p, x
        m = t * a - m
        t, r = divmod(d - m * m, t)
        assert r == 0 and t > 0
        a = (m + b) // t
        if t == 1:
            return k, x


def fisher():
    data = json.loads(Path(__file__).with_name("curves10.json").read_text())
    for i, d in [(12, 828680528299), (16, 288950584484881)]:
        model = [1, 0, 0, *data[i - 1][:2]]
        assert gp.core(gp.ellinit(model)[11]) == d
        z = inspect(model, d, 5)
        print(i, z, flush=True)
        assert z["delta"] == 6 and z["t"] == 0
        upper = z["ambient"]
        if i == 16:
            p = 442271
            assert p in z["tests"] and p % 5 == 1 and gp.kronecker(d, p) == 1
            k, u = pell_residue(d, p, 103687)
            value = pow(u, (p - 1) // 5, p)
            print("Pell", k, u, value)
            assert (k, u, value) == (919926, 421047, 369986)
            upper -= 1
        assert upper == z["delta"]
        print("Selmer dimensions (forward, dual)", 0, upper, flush=True)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    fisher()
