"""Connect the recovered quadratic function to lift12.cjs. Normalize the vertical support before the affine solve.

Run this file from the Fisher directory with recovery12 on PYTHONPATH.
It uses the normalizations of finish12.py and checks every stored branch.
"""

import json
import subprocess
from fractions import Fraction
from math import lcm, isqrt, gcd
from residual12 import extras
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


# q : n,x,y,z for x^2-d*y^2=n*z^2. All odd valuations away
# from the base support are confined to one of the primes over q.
CONICS = {
    107: (9309,2706715,-2,20759),
    97: (14065,1850722,-1,13587),
    36497: (-547455,14619869,-28,28219),
    25793: (-77379,-22647793,-26,24715),
    1780201: (10681206,-164945617,-25,49987),
    51721: (-103442,2546087,3,3071),
    17669: (-265035,-13173443,-26,38195),
}


def modifier(D):
    out=[1,0]
    info=[]
    for q in extras(D):
        n,x,y,z=CONICS[q]
        assert isprime(q) and gcd(x,y)==1 and z and x*x-d*y*y==n*z*z
        u=abs(n)
        for p in places[1:]:
            while not u%p:
                u//=p
        assert u==q and z%q and y%q
        # Choose the sign giving exactly the same prime of K as D.
        roots=[]
        for sign in (1,-1):
            r=(-x*pow(sign*y,-1,q))%q
            assert (r*r-d)%q==0
            if all((int(a.a)+r*int(a.b))%q==0 for a in D):
                roots.append((sign,r))
        assert len(roots)==1
        sign,r=roots[0]
        out=multiply(out,[x,sign*y],d)
        info.append([q,r,sign])
    return out,info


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
    g,info = modifier(D)
    shift = multiply(shift,g,d)
    print("residual cancellation",scale,index,info,flush=True)
    vals = {p:[multiply(t,shift,d) for t in row] for p,row in raw.items()}
    payload = dict(extra=0,values={str(p):list(map(str,row[0])) for p,row in vals.items()})
    path = Path(f"lift12_input_{scale}_{index}.json")
    path.write_text(json.dumps(payload,indent=1))
    out = json.loads(subprocess.check_output(["node",str(HERE/"lift12.cjs"),str(path)]))
    assert out["obs"] == [0,0,0], out
    constants = [list(map(int,row)) for row in out["constants"]]
    assert len(constants) == 4
    print("target",out["target"],"obstructions",out["obs"],"classes",out["masks"],flush=True)
    for c in constants:
        for p,row in vals.items():
            assert row and all(kummer(multiply(t,c,d),p) for t in row)
    # Constants below are for the original unscaled quadratic function.
    original = [multiply(c,shift,d) for c in constants]
    out["residual"] = info
    out["original"] = [list(map(str,row)) for row in original]
    Path(f"lift12_result_{scale}_{index}.json").write_text(json.dumps(out,indent=1))
    return original


def run():
    b,g,_=normalize()
    coeff=second(b,g)
    data=prepare(coeff)
    from audit_marked12 import compact, read, check
    torsion=[2*A,-2*s]
    rows={}
    results={}
    for scale,I in calc(coeff):
        raw={p:list(at_finite(data,scale,p) if p else at_infinity(data,scale))
             for p in places}
        rows[str(scale)]={str(p):[compact(p,t) for t in ts] for p,ts in raw.items()}
        choices=[solve(scale,I,index,raw) for index in (0,1)]
        results[str(scale)]={str(j):json.loads(Path(f"lift12_result_{scale}_{j}.json").read_text())
                             for j in range(2)}
        def same(a,b):
            z=multiply(a,b,d)
            return quotient_square(z) or quotient_square(multiply(z,torsion,d))
        for c in choices:
            for i,a in enumerate(c):
                assert not any(same(a,b) for b in c[:i])
        for a in choices[0]:
            assert sum(same(a,b) for b in choices[1]) == 1
        print(scale,"four distinct classes agreed under both normalizations")
    assert rows==read("branches32.json")
    assert results==read("marked32.json")
    print(check(results,rows),"local memberships independently verified")


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    run()
