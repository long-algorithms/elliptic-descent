"""Verify two ternary restrictions of entry 16, model zero, using fractions."""
import json
from fractions import Fraction as Q
from pathlib import Path
from math import isqrt

def read(name):
    return json.loads(Path(name+".json").read_text())

def add(a,b):
    return tuple(x+y for x,y in zip(a,b,strict=True))

def neg(a):
    return tuple(-x for x in a)

def times(s,a):
    return tuple(s*x for x in a)

def L(a,b):
    x,y=a
    u,v=b
    return (x*u+14595*y*v,x*v+y*u)

def inv(a):
    x,y=a
    return times(Q(1)/(x*x-14595*y*y),(x,-y))

def data():
    doc=read("dlfour16_1")
    assert doc["D"]==14595 and isqrt(14595)**2!=14595
    d=tuple(Q(*q) for q in doc["d"])
    fixed=read("pencil9_16")["0"]["fixed"]
    lam=tuple(Q(t) for z in fixed for t in z)
    def product(a,b):
        return (add(L(a[:2],b[:2]),L(d,L(a[2:],b[2:])))+
                add(L(a[2:],b[:2]),L(a[:2],b[2:])))
    # eta = r(r+8)(r+12) / coefficient_e(lambda).
    eta=L(L((0,1),(8,1)),L((12,1),inv(lam[2:])))+(0,0)
    A,B=read("pair9_16_0")[1]
    assert len(A)==len(B)==10
    G=[[None]*4 for _ in range(4)]
    def bar(z):
        return (Q(z[0]),-Q(z[1]),0,0)
    m=0
    for i in range(4):
        for j in range(i,4):
            z=add(product(lam,bar(A[m])),bar(B[m]))
            G[i][j]=G[j][i]=times(Q(1,1+(i!=j)),product(eta,z))
            m+=1
    return d,G,product

def restrict(W,G,mul):
    assert len(W)==3 and all(len(c)==16 for c in W)
    P=[[tuple(Q(c[i+j]) for j in (0,8,4,12)) for i in range(4)] for c in W]
    def entry(x,y):
        a=(0,0,0,0)
        for i in range(4):
            for j in range(4):
                a=add(a,mul(G[i][j],mul(x[i],y[j])))
        assert a[2:]==(0,0)
        return a[:2]
    H=[[entry(x,y) for y in P] for x in P]
    # Complete squares using successive leading pivots.
    out=[]
    while H:
        a=H[0][0]
        out.append(a)
        u=inv(a)
        H=[[add(v,neg(L(L(row[0],w),u))) for v,w in zip(row[1:],H[0][1:])]
           for row in H[1:]]
    return out

def unit(a):
    # Choose r = 14 mod 17. Track the exact denominator valuation.
    x,y=a
    h=x.denominator*y.denominator
    z=14
    m=17
    for _ in range(12):
        assert (z*z-14595)%m==0
        b=int(x*h)+int(y*h)*z
        if b%m:
            def strip(t):
                i=0
                while t%17==0:
                    i+=1
                    t//=17
                return i,t
            i,u=strip(b)
            j,w=strip(h)
            return i-j,u*pow(w,-1,17)%17
        m*=m
        z=(z-(z*z-14595)*pow(2*z,-1,m))%m
    raise ArithmeticError("increase precision")

def run():
    d,G,mul=data()
    assert unit(d)==(4,15) and 7**2%17==15
    square={x*x%17 for x in range(1,17)}
    models=read("restrictions16")
    for name,expected in [("first",[(5,12),(7,8),(8,10)]),
                          ("second",[(5,12),(7,10),(8,12)])]:
        pivots=restrict(models[name],G,mul)
        assert list(map(unit,pivots))==expected
        (i,a),(j,b),(k,c)=expected
        assert i%2==j%2!=k%2
        test=(-a*pow(b,-1,17))%17
        assert (test in square)==(name=="second")
        print(name,expected,"opposite ratio",test,"isotropic at r=14 mod 17",test in square)

if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    run()
