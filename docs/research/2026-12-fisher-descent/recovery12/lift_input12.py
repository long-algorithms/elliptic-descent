"""Connect the recovered quadratic function to lift12.cjs. Pending end-to-end replay.

Run this file from the Fisher directory with recovery12 on PYTHONPATH.
It uses the normalizations of finish12.py and checks every stored branch.
"""

import json
import subprocess
from fractions import Fraction
from math import lcm, isqrt
from pathlib import Path
from flint import arb, ctx
from sympy import isprime
from check_bar2_12 import normalize, second
from mixed12 import prepare, value, gp, balls, Real
from read8 import finite_points, real_points
from eta_lift import vp, square_in_algebra, multiply, norm, input_data
from finish12 import small
from vertical12 import calc

HERE = Path(__file__).resolve().parent
CERT = json.loads((HERE / "lift12.json").read_text())
A, B, places, d, s, _, _ = input_data(12)
assert (A, B, d, s) == tuple(int(CERT["curve"][k]) for k in ("A","B","d","s"))
assert places == CERT["places"]


def integral_pair(pair):
    q = lcm(*(x.denominator for x in pair))
    # The multiplier is a rational square, including at 2.
    return [int(x * q * q) for x in pair]


def signs(a, b):
    t = b * arb(d).sqrt()
    assert not (a+t).contains(0) and not (a-t).contains(0)
    u, v = (1 if a+t > 0 else -1), (1 if a-t > 0 else -1)
    return [u, 0] if u == v else [0, u]


def at_infinity(data, scale):
    with ctx.workprec(4096):
        for P in real_points(12, scale):
            h = value(scale, data, list(map(Real, P.X)), *map(Real, P[1:5]))
            yield signs(h.a.v, h.b.v)


def at_finite(data, scale, p):
    for P in finite_points(12, p, scale):
        cv = balls(p, P.precision)
        h = value(scale, data, list(map(cv, P.X)), *map(cv, P[1:5]))
        z = h.a.v, h.b.v
        E = min(int(t.padicprec(p)) for t in z)
        pair = [Fraction(str(gp.lift(t))) for t in z]
        N = norm(pair, d)
        assert N and E + min(vp(x,p) for x in pair) - vp(N,p) > 2*(p==2)
        yield integral_pair(pair)


def residual(D):
    # In this run the part outside S is a single degree-one prime of exponent 1.
    n = abs(int(D[0].a*D[1].b - D[1].a*D[0].b))
    assert n
    for p in places[1:]:
        while n % p == 0:
            n //= p
    assert n in [row["extra"] for row in CERT["systems"][1:]]
    assert isprime(n) and pow(d,(n-1)//2,n) == 1
    # A generator of D locally at both primes has the same valuations
    # modulo 2 as the normalized function. At a good odd split prime this
    # suffices because all pairs of units are in the local Kummer image.
    for j in range(4):
        z = D[0] + D[1]*j
        assert z.a.denominator == z.b.denominator == 1
        g = [int(z.a), int(z.b)]
        if vp(norm(g,d), n) == 1:
            return n, g
    raise AssertionError("no local ideal generator")


def kummer(g,p):
    basis = [[2*(int(z)+A),-2*s] for z in CERT["probes"][str(p)]]
    classes = [[1,0]]
    for h in basis:
        classes += [multiply(t,h,d) for t in classes]
    return any(square_in_algebra(multiply(g,t,d),d,p) for t in classes)


def quotient_square(g):
    # For comparing choices from two normalizations globally.
    a,b = g
    n = norm(g,d)
    if n <= 0 or a <= 0 or isqrt(n)**2 != n:
        return False
    u = 2*(a+isqrt(n))
    return isqrt(u)**2 == u or isqrt(u*d)**2 == u*d


def solve(scale,I,index,raw):
    m,D = small(I,index)
    shift = integral_pair([Fraction(str(m.a)),Fraction(str(m.b))])
    extra, g = residual(D)
    vals = {p:[multiply(t,shift,d) for t in row] for p,row in raw.items()}
    vals[extra] = [g]
    payload = dict(extra=extra,values={str(p):list(map(str,row[0])) for p,row in vals.items()})
    path = Path(f"lift12_input_{scale}_{index}.json")
    path.write_text(json.dumps(payload,indent=1))
    out = json.loads(subprocess.check_output(["node",str(HERE/"lift12.cjs"),str(path)]))
    assert out["obs"] == [0,0,0], out
    constants = [list(map(int,row)) for row in out["constants"]]
    assert len(constants) == 4
    for c in constants:
        for p,row in vals.items():
            assert row and all(kummer(multiply(t,c,d),p) for t in row)
    # Constants below are for the original unscaled quadratic function.
    original = [multiply(c,shift,d) for c in constants]
    out["original"] = [list(map(str,row)) for row in original]
    Path(f"lift12_result_{scale}_{index}.json").write_text(json.dumps(out,indent=1))
    return original


def run():
    b,g,_=normalize()
    coeff=second(b,g)
    data=prepare(coeff)
    torsion=[2*A,-2*s]
    for scale,I in calc(coeff):
        raw={p:list(at_finite(data,scale,p) if p else at_infinity(data,scale))
             for p in places}
        choices=[solve(scale,I,index,raw) for index in (0,1)]
        def same(a,b):
            z=multiply(a,b,d)
            return quotient_square(z) or quotient_square(multiply(z,torsion,d))
        for c in choices:
            for i,a in enumerate(c):
                assert not any(same(a,b) for b in c[:i])
        for a in choices[0]:
            assert sum(same(a,b) for b in choices[1]) == 1
        print(scale,"four distinct classes agreed under both normalizations")


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    run()
