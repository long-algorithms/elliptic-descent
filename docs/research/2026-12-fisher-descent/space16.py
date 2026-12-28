"""Verify a six-dimensional rational restriction for constructing the first tangent."""
from plane16 import (read,model,m,n,det,normM,mul,zero,add,inv,Q)
from flint import fmpz_mat
from math import gcd,lcm,isqrt

def setup():
    H=model(m,n)
    D=det(H)
    Di=mul(inv(normM(D))+(0,0),D[:2]+tuple(-t for t in D[2:]))
    assert mul(D,Di)==(1,0,0,0)
    return [[mul(z,Di) for z in row] for row in H]

def vectors():
    # blocks of three in order 1,e,r,re
    Y=read("space16")
    assert len(Y)==6 and all(len(row)==12 for row in Y)
    assert fmpz_mat([list(map(int,row)) for row in Y]).rank()==6
    return [[tuple(Q(row[j+k]) for k in [0,6,3,9]) for j in range(3)] for row in Y]

def gram(P,V):
    def entry(x,y):
        a=zero
        for i in range(3):
            for j in range(3):
                a=add(a,mul(P[i][j],mul(x[i],y[j])))
        return a
    return [[entry(x,y) for y in V] for x in V]

def restriction():
    G=gram(setup(),vectors())
    assert not any(z[3] for row in G for z in row)
    den=lcm(*(z[2].denominator for row in G for z in row))
    A=fmpz_mat([[int(z[2]*den) for z in row] for row in G])
    A=A/gcd(*map(int,A.entries()))
    ds=[1]+[int(fmpz_mat([row[:i] for row in A.tolist()[:i]]).det()) for i in range(1,7)]
    assert all(ds) and sum(x*y<0 for x,y in zip(ds,ds[1:]))==3
    t=abs(ds[-1])
    assert t.bit_length()==6170 and isqrt(t)**2==t
    print("six-space verified, signature (3,3), determinant bits",t.bit_length())
    return A

if __name__=="__main__":
    if not __debug__:raise RuntimeError("enable assertions")
    restriction()
