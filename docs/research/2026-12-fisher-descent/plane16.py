"""Fisher 16, model zero. Exact local checks on a globally soluble plane."""
from math import isqrt
from cypari2 import Pari
from restrictions16 import data, add, neg, times, L, inv, read, Q

m,n=22682697053963771572421418,9344499910278226296575941
base=[2,3,5,7,11,13,17,19,23,31,47,59,61,89,139,163,223,359,499,
      1103,1321,2069,3343,4817,5981,6337,6637,10601,442271,110499709,
      282592178578295700576793]
d,G,mul=data()
g=tuple(map(Q,read("pencil9_16")["0"]["fixed"][1]))
eta=L(L((0,1),(8,1)),L((12,1),inv(g)))
T=[[mul(inv(eta)+(0,0),x) for x in row] for row in G]
zero=(0,)*4
one=(1,0,0,0)

def model(m,n):
    W=[[0,0,1,0],[0,0,0,1],[m,n,0,0]]
    def entry(x,y):
        a=zero
        for i in range(4):
            for j in range(4):
                a=add(a,times(x[i]*y[j],T[i][j]))
        return a
    return [[entry(x,y) for y in W] for x in W]

def det(F):
    if not F:return one
    s=zero
    for j,x in enumerate(F[0]):
        S=[row[:j]+row[j+1:] for row in F[1:]]
        s=add(s,times((-1)**j,mul(x,det(S))))
    return s

def normL(z):
    a,b=z
    return a*a-14595*b*b

def normM(z):
    return add(L(z[:2],z[:2]),neg(L(d,L(z[2:],z[2:]))))

def signL(x,i):
    a,b=x[0],i*x[1]
    if a*b>=0:return (a+b>0)-(a+b<0)
    return (1 if a>0 else -1)*(1 if normL(x)>0 else -1)

def sign(z,i,j):
    a,b=signL(z[:2],i),j*signL(z[2:],i)
    return a if a*b>0 or signL(normM(z),i)>0 else b

def strip(z):
    assert z
    z=abs(z)
    for p in base:
        while z%p==0:z//=p
    return z

def verify():
    gp=Pari()
    gp.allocatemem(256*1024**2,silent=True)
    assert all(gp.isprime(p) for p in base)
    assert all(signL(d,i)==1 for i in (-1,1))
    # t=h*e is integral and generates M.
    h=isqrt(d[0].denominator)
    a,b=times(h*h,d)
    assert a.denominator==b.denominator==1 and b
    assert strip(h)==1
    t=gp("x")
    f=(t*t-int(a))**2-14595*int(b)**2
    assert gp.polisirreducible(f)
    nf=gp.nfinit(f)
    r=gp.Mod((t*t-int(a))/int(b),f)
    def field(z):
        u,v,w,y=map(lambda x:gp(str(x)),z)
        return u+v*r+(w+y*r)*t/h
    H=model(m,n)
    D=det(H)
    A=normL(normM(D))
    assert gp.norm(field(D))==gp(str(A))
    for row in H:
        for z in row:
            assert all(strip(x.denominator)==1 for x in z)
    assert strip(A.denominator)==1
    q=strip(A.numerator)
    assert q.bit_length()==1270 and gp.isprime(q)
    decomp=[(p,v) for p in base+[q] for v in nf.idealprimedec(p)]
    assert len(decomp)==95
    orders=sorted((int(v[3]),int(nf.idealval(field(D),v))) for p,v in decomp if p==q)
    assert orders==[(1,0),(1,1),(2,0)]
    print("proved prime",q)
    print("residue degrees and determinant orders",orders)
    for perm in [(0,1,2),(2,1,0)]:
        U=[[H[i][j] for j in perm] for i in perm]
        a=U[0][0]
        b=det([row[:2] for row in U[:2]])
        assert a!=zero and b!=zero and det(U)==D
        # Diagonal entries a,b/a,D/b. Isotropy iff (-b,-a*b*D) splits.
        x,y=neg(b),neg(mul(a,mul(b,D)))
        for i in (1,-1):
            for j in (-1,1):
                assert sign(x,i,j)==1 or sign(y,i,j)==1
        u,v=field(x),field(y)
        for p,w in decomp:
            assert nf.nfhilbert(u,v,w)==1,(perm,p)
        print(perm,"four real and",len(decomp),"finite checks passed")

if __name__=="__main__":
    if not __debug__:raise RuntimeError("enable assertions")
    verify()
