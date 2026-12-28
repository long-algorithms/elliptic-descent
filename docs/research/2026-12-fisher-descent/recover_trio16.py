"""Generate an alternative six-space and three rows over the quadratic subfield.

Discovery can depend on PARI and LLL. Use checktrio16.py for proof.
"""
from recover_restrictions16 import (Z,read,L,M,r,e,d,trace,part,integral,scale,
                                     gcd,ker,big,gp)
from flint import fmpq_mat as R, fmpz
from math import isqrt
from space16 import setup
from plane16 import model,det,m,n,normL,normM,base,strip
import json

def forms():
    P=[[M(L(*map(str,z[:2])),L(*map(str,z[2:]))) for z in row] for row in setup()]
    G=trace(part(trace(P,e),1),r)
    return [integral(part(G,i)) for i in (0,1)]

def bits(Z0):
 return max(z.bit_length() for z in Z0.entries())
def top(X,i,j=None):return Z(X.tolist()[i:j])
def prim(X):return X/gcd(*map(int,X.entries()))
def split2(V,Y):
 # X rows integral, inside perp of Y[:4] and complementary to Y
 N=Y.nrows()
 # kernel below computes orthogonal lattice.
 A=ker((top(Y,0,N-2)*V).transpose())
 print("perp",bits(A),flush=True)
 H,N0=(A*V*Y.transpose()).hnf(transform=True)
 X=top(N0,0,2)*A
 # reduce by Y using rounded least squares
 def reduced(X):
    W=R(X*Y.transpose())*R(Y*Y.transpose()).inv()
    Q0=Z([[(2*t.numerator+t.denominator)//(2*t.denominator) for t in row] for row in W.tolist()])
    return X-Q0*Y
 X=reduced(X)
 print("complement",bits(X))
 Z0=top(Y,N-2)
 B=X*V*Z0.transpose()
 C=X*V*X.transpose()
 D=int(B.det())
 print("B",bits(B),"D",abs(D).bit_length(),"C",bits(C))
 # for basis Z0 + t A X + t A E Z0, A B skew
 # E=-C*B^-t/2, A=skew B^-1.
 # free skew in E B^t chooses translate/minimal denominators
 I=Z([[0,-1],[1,0]])
 K=Z([[B[1,1],-B[0,1]],[-B[1,0],B[0,0]]])
 L0=I*K
 P0=prim(L0*(X*(2*D)-C*K.transpose()*Z0))
 print("direction",bits(P0))
 assert P0*V*P0.transpose()==Z(2,2)
 basis=Z([Z0.entries(),P0.entries()])
 basis=ker(ker(basis.transpose()).transpose())
 print("saturated basis",bits(basis))
 return [Z(2,Y.ncols(),row) for row in basis.tolist()]

def run():
    U,V=forms()
    Y=Z([list(map(int,row)) for row in read("space16")])
    assert Y*V*Y.transpose()==Z(6,6)
    a,b=split2(V,Y)
    W=Z(Y.tolist()[:-2]+(b-1108*a).tolist())
    assert W*V*W.transpose()==Z(6,6)
    J=prim(W*U*W.transpose())
    h=-int(J.det())
    assert h>0 and isqrt(h)**2==h
    q=strip(normL(normM(det(model(m,n)))).numerator)
    y=strip(isqrt(h))
    while y%q==0:y//=q
    assert y.bit_length()==3105 and fmpz(y).is_probable_prime()
    for p in base+[q,y]:
        if p>1000:gp.addprimes(p)
    R0=big(J)
    assert R0.nrows()==3
    X=ker(ker((R0*W).transpose()).transpose())
    assert X*V*X.transpose()==X*U*X.transpose()==Z(3,3)
    return [list(map(str,row)) for row in X.tolist()]

if __name__=="__main__":
    if not __debug__:raise RuntimeError("enable assertions")
    rows=run()
    with open("trio16_replay.json","w") as f:json.dump(rows,f,indent=1)
    print("same as archive",rows==read("trio16"))
