"""Normalize the tangent and expose the first quartic-field half-section."""
from check_transfer16 import verify
from pencil9 import read
from quartic9 import Q,IJ,key

def normalized():
    M,L,d,E,R,Z,lin=verify()
    doc=read("norm16")
    def unpack(v):
        assert len(v)==4
        return M(L(*v[:2]),L(*v[2:]))
    c=unpack(doc["c"])
    A,B,W=map(unpack,doc["solution"])
    assert W!=0 and c!=0 and A*A-E*B*B==c*W*W
    s,t=A/W,B/W
    a=R[0]
    vec=list(map(unpack,doc["direction"]))
    assert len(vec)==4
    u=sum(vec[i]*R[i] for i in range(4))
    v=sum(vec[i]*Z[i] for i in range(4))
    assert u*u-E*v*v==a*c
    l=[(u*R[i]-E*v*Z[i])/a for i in range(4)]
    w=[(u*Z[i]-v*R[i])/a for i in range(4)]
    L0=[(s*x-E*t*y)/c for x,y in zip(l,w)]
    Z0=[(s*y-t*x)/c for x,y in zip(l,w)]
    assert all(L0[i]*L0[j]-E*Z0[i]*Z0[j]==R[key(i,j)] for i,j in IJ)
    print("norm equation and all ten normalized products verified")
    return M,L,lin,L0,Z0

def half_coefficients():
    M,L,lin,L0,Z0=normalized()
    def bar(z):return L(z.a,-z.b)
    S=[[L(*z) for z in row] for row in read("pair9_16_0")[0]]
    # Compute on X without taking any new roots. Rows are linear in (x,y).
    lam = [M(L(*z)) for z in read("line_16_0")]

    def project(first, second, conjugate=False):
        def col(k, l):
            vector = S[key(k, l)]
            return [bar(z) for z in vector] if conjugate else vector

        terms = [
            (u * v, col(k, l))
            for k, u in enumerate(first)
            for l, v in enumerate(second)
        ]
        return [sum(c * seq[h] for c, seq in terms) for h in range(8)]

    def coord(z):
        return [str(u) for u in (z.a.a, z.a.b, z.b.a, z.b.b)]

    m0 = project(lam, lam)
    gamma = project([M(bar(x.a)) for x in lam], lin, True)
    alpha = project(lam, L0)
    assert (
        any(z != 0 for z in m0)
        and any(z != 0 for z in gamma)
        and any(z != 0 for z in alpha)
    )
    return {
        "m": list(map(coord, m0)),
        "A": list(map(coord, alpha)),
        "B": list(map(coord, gamma)),
        "cross": str(2 * Q(read("beta_16")[2])),
    }


if __name__=="__main__":
    if not __debug__:raise RuntimeError("enable assertions")
    result=half_coefficients()
    print("coefficient rows",[(key,len(result[key])) for key in ("m","A","B")])
