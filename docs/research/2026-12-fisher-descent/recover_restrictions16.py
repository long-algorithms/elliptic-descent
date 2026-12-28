"""Discovery for the two restrictions. Run restrictions16.py to check the fixed output independently."""
from pencil9 import read,quadratic,form_matrix,Q
from fibre9 import extension
from math import gcd,lcm
from flint import fmpz_mat as Z
from cypari2 import Pari
gp=Pari()
gp.allocatemem(256*1024**2,silent=True)
doc=read('dlfour16_1')
k=doc["D"]
L=quadratic(k)
L.inv=lambda z:L(1)/z
d=L(*[Q(*z) for z in doc['d']])
M=extension(L,d)
r=L(0,1)
e=M(0,1)
h=read("pencil9_16")["0"]
lam=M(*[L(*z) for z in h["fixed"]])
A,B=[form_matrix([L(v[0],-Q(v[1])) for v in w]) for w in read("pair9_16_0")[1]]
T=[[lam*a+b for a,b in zip(u,v)] for u,v in zip(A,B)]
def integral(a):
    den=lcm(*(int(t.denominator) for row in a for t in row))
    F=Z([[int(t*den) for t in row] for row in a])
    return F/gcd(*map(int,F.entries()))
def trace(F,y):
    n=len(F)
    return [[F[i%n][j%n]*([1,y,y*y][i//n+j//n]) for j in range(2*n)] for i in range(2*n)]
def part(F,i):
    return [[(t.a,t.b)[i] for t in row] for row in F]
def scale(F,s):
    return [[t*s for t in row] for row in F]
def mat(A):
    return gp.matrix(A.nrows(),A.ncols(),[int(x) for x in A.entries()])
def tr(eta):
    F=trace(scale(T,eta),e)
    G=trace(part(F,1),r)
    return [integral(part(G,i)) for i in (0,1)]
for x in [282592178578295700576793,110499709,442271]:
    gp.addprimes(x)
def dim(W):
    if W.type()=="t_MAT":return W.ncols()
    if W.type()=="t_COL":return 1
    return 0
def solve(V):
    w=mat(V).qfsolve()
    if dim(w)==0:return None
    W=Z(gp.Mat(w).python()).transpose()
    assert W*V*W.transpose()==Z(W.nrows(),W.nrows())
    return W.lll()

eta=M(1)/lam.b*r*(8+r)*(12+r)
U,V=tr(eta)
def ker(A):
    H,N=A.hnf(transform=True)
    return Z(N.tolist()[A.rank():]).lll()
def orth(V,W):
    # Saturate first. Extend to a unimodular matrix.
    K=ker(W.transpose())
    H,N=K.transpose().hnf(transform=True)
    X=Z(N.tolist()[:K.nrows()]).lll()
    Y=Z(N.tolist()[K.nrows():]).lll()
    assert Y.rank()==W.rank() and Y*V*Y.transpose()==Z(W.nrows(),W.nrows())
    K=ker(X*V*Y.transpose())
    return K*X,Y
def big(V):
    W=solve(V)
    if not W:return None
    n=V.nrows()
    while 2*W.nrows()<n:
        X,Y=orth(V,W)
        F=X*V*X.transpose()
        F=F/gcd(*map(int,F.entries()))
        print('part',W.nrows(),F.nrows(),int(F.det()).bit_length(),flush=True)
        Z0=solve(F)
        if Z0 is None:break
        W=Z(Y.tolist()+(Z0*X).tolist()).lll()
    W=ker(ker(W.transpose()).transpose())
    assert W*V*W.transpose()==Z(W.nrows(),W.nrows())
    return W


def run():
    Y=big(V)
    assert Y.nrows()==8
    J=Y*U*Y.transpose()
    J=J/gcd(*map(int,J.entries()))
    H=big(J)
    assert H.nrows()==3
    W=H*Y
    axis=Z([[-204,-136,578,-442,374,136,170,-51]])*Y
    k0=int((axis*U*axis.transpose())[0,0])
    assert k0
    R=W*k0-2*W*U*axis.transpose()*axis
    N=ker(ker(R.transpose()).transpose())
    def encode(W):
        assert W.rank()==3
        for A in [U,V]:
            assert W*A*W.transpose()==Z(3,3)
        return [list(map(str,row)) for row in W.tolist()]
    return dict(first=encode(W),second=encode(N))

if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    import json
    out=run()
    with open("restrictions16_replay.json","w") as f:
        json.dump(out,f,indent=1)
    print("same bases as archive",out==read("restrictions16"))
