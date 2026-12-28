"""Verify a ternary over L and an obstruction to one further restriction."""
from plane16 import Q,read,L,d,inv,det,normM,model,m,n,mul,zero
from space16 import gram,setup

def read_vectors(name):
    rows=read(name)
    assert len(rows)==3 and all(len(row)==12 for row in rows)
    return [[tuple(Q(row[i+j]) for j in (0,6,3,9)) for i in range(3)] for row in rows]

def check(X):
    delta=det(model(m,n))
    H=gram(setup(),X)
    assert all(v[2:]==(0,0) for row in H for v in row)
    x=det(X)
    assert x!=zero
    z=mul(x,mul(inv(normM(delta))+(0,0),delta[:2]+tuple(-a for a in delta[2:])))
    assert z[:2]==(0,0) and det(H)==mul(z,z)
    return [[L(v[:2],inv(d)) for v in row] for row in H]

def rational(F):
    k=14595
    return [[F[i%3][j%3][1-(i//3+j//3)%2]*(k if min(i,j)>=3 else 1)
             for j in range(6)] for i in range(6)]

def pivots(A):
    while A:
        a=A[0][0]
        assert a
        yield a
        A=[[x-row[0]*y/a for x,y in zip(row[1:],A[0][1:])] for row in A[1:]]

def unit(x,p):
    def split(a):
        assert a
        n=0
        while a%p==0:
            a//=p
            n+=1
        return n,a
    i,u=split(x.numerator)
    j,v=split(x.denominator)
    return i-j,u*pow(v,-1,p)%p

def hasse(ds,p):
    bits=0
    for i,x in enumerate(ds):
        a,u=unit(x,p)
        for y in ds[:i]:
            b,v=unit(y,p)
            bits+=a*b*((p-1)//2)+b*(pow(u,(p-1)//2,p)!=1)+a*(pow(v,(p-1)//2,p)!=1)
    return (-1)**(bits%2)

if __name__=="__main__":
    if not __debug__:raise RuntimeError("enable assertions")
    F=check(read_vectors("trio16"))
    ds=list(pivots(rational(F)))
    print("Ternary restriction over L verified")
    for p in (11,17,89):
        assert hasse(ds,p)==-1
        print("Trace Hasse invariant at",p,"is -1")
