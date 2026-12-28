"""Quadratic descent for a conic over M. Search parameters are explicit.

A discovery tool. A solution is checked by exact substitution. Failure says
nothing about solubility. Solver hints need not be proven primes for replay
of the separate final certificate. Use in a dedicated process.
"""
from recover_trio16 import (L,M,r,e,d,gp,ker,Z,R,integral,trace,part,scale,
                            prim,bits,top,split2,big,isqrt,fmpz)
from recover_restrictions16 import k,mat,dim
from math import lcm

def dot(a,b):
    return sum(x*y for x,y in zip(a,b,strict=True))

def gram(X,P):
    return [[dot([dot(row,x) for row in P],y) for y in X] for x in X]

def flat(z):
    return [z.a.a,z.a.b,z.b.a,z.b.b]

def pack(row):
    return M(L(*row[:2]),L(*row[2:]))

def discard(a,primes):
    a=abs(int(a))
    assert a
    for p in primes:
        while a%p==0:a//=p
    return a

def sat(X):
    return ker(ker(X.transpose()).transpose())

def saturate(I):
    A=R([row[:4] for row in I.tolist()]).inv()*R(I)
    for j in range(4,I.ncols()):
        v=A.transpose().tolist()[j]
        den=lcm(*(int(x.denominator) for x in v))
        if den==1:continue
        W=Z([[int(x*den)] for x in v]+[[den]])
        h,T=W.hnf(transform=True)
        B=Z([row[:4] for row in T.tolist()[1:]]).lll()
        A=R(B)*A
    assert all(t.denominator==1 for t in A.entries())
    return Z([[int(x) for x in row] for row in A.tolist()]).lll()

def opposite(Y,V,Z,ker,prim):
 A=ker((Z(Y.tolist()[:-1])*V).transpose())
 x=Z([next(row for row in A.tolist() if (Z([row])*V*Y.transpose())[0,Y.nrows()-1])])
 w=Z([Y.tolist()[-1]])
 B=x*int(2*(x*V*w.transpose())[0,0])-w*int((x*V*x.transpose())[0,0])
 W=Z(Y.tolist()[:-1]+prim(B).tolist())
 assert W*V*W.transpose()==Z(Y.nrows(),Y.nrows())
 return ker(ker(W.transpose()).transpose())

def clean(B,A0,A1):
 n=B.ncols()
 D=Z([A0.entries(),A1.entries()]+[row+[0]*n for row in B.tolist()[:-2]]+[[0]*n+row for row in B.tolist()[:-2]])
 S=ker(ker(D.transpose()).transpose())
 E=ker(top(D,2).transpose())
 H,N=(S*E.transpose()).hnf(transform=True)
 S=top(N*S,0,2)
 K=top(D,2)
 W=R(S*K.transpose())*R(K*K.transpose()).inv()
 Q0=Z([[(2*t.numerator+t.denominator)//(2*t.denominator) for t in row] for row in W.tolist()])
 S=(S-Q0*K).lll()
 print('clean',bits(S))
 return [Z(2,n,row) for row in S.tolist()]

def rational_solve(A,extra):
    gp.allocatemem(768*1024**2,silent=True)
    adj=Z(mat(A).matadjoint().python())
    C=Z([row+[0] for row in adj.tolist()]+[[0,0,0,k]])
    print("extra",extra(int(C.det())),flush=True)
    for l,pwr in gp.factor(extra(int(C.det()))).python():gp.addprimes(l)
    w=mat(C).qfsolve()

    if not dim(w):return
    x=Z([[int(w[i])] for i in range(3)])
    assert x.transpose()*adj*x==Z([[-k*int(w[3])**2]])
    if w[3]==0:
        xx=adj*x
        return [L(int(t)) for t in xx.entries()]
    K=ker(x)
    B=K*A*K.transpose()
    s=isqrt(-int(B.det())//k)
    assert s*s*k==-int(B.det()) and B[0,0]
    v=[L(B[0,0]*b-B[0,1]*a,s*a) for a,b in K.transpose().tolist()]
    assert sum(v[i]*v[j]*A[i,j] for i in range(3) for j in range(3))==0
    return v

def solve_conic(P,Y,primes,turn,first,fixed,second):
    """P normalized by its determinant. Y is a maximal totally isotropic
    space for the re coefficient, or None to compute one. The turn flag
    selects the other component. first and second are pencil parameters.
    fixed chooses a row shear before the second pencil.
    """
    primes=list(primes)
    for p in primes:
        if p>1000:gp.addprimes(p)
    G=trace(part(trace(P,e),1),r)
    U,V=[integral(part(G,i)) for i in (0,1)]
    state=gp.getrand()
    if Y is None:Y=big(V)
    assert Y.nrows()==6 and Y*V*Y.transpose()==Z(6,6)
    if turn:Y=opposite(Y,V,Z,ker,prim)
    a,b=split2(V,Y)
    W=Z(Y.tolist()[:-2]+(first*a+b).tolist())
    assert W*V*W.transpose()==Z(6,6)
    J=prim(W*U*W.transpose())

    def extra(t):return discard(t,primes)
    def hints(A):
        h=-int(A.det())
        assert h>0 and isqrt(h)**2==h
        y=extra(isqrt(h))
        if y!=1:
            # A prime residual is a speed heuristic only.
            print("hint bits",y.bit_length(),flush=True)
            assert fmpz(y).is_probable_prime()
            gp.addprimes(y)
            primes.append(y)
    hints(J)
    gp.setrand(state)
    D=big(J)
    assert D.nrows()==3
    X=sat(D*W)
    assert X*U*X.transpose()==X*V*X.transpose()==Z(3,3)
    W=sat(W)
    J=prim(W*U*W.transpose())
    B=sat(integral((R(X)*R(W.transpose())*R(W*W.transpose()).inv()).tolist()))
    B=Z([[1,fixed,0],[0,1,0],[0,0,1]])*B
    assert B*J*B.transpose()==Z(3,3)
    a,b=clean(B,*split2(J,B))
    rows=Z(B.tolist()[:1]+(a*second+b).tolist())*W
    X=[[M(L(row[i],row[i+6]),L(row[i+3],row[i+9])) for i in range(3)]
       for row in rows.tolist()]
    H=gram(X,P)
    assert not any(v.b for row in H for v in row)
    F=scale(part(H,0),d.inv())
    A,C=[integral(part(trace(F,r),i)) for i in (0,1)]
    hints(C)
    gp.setrand(state)
    D=big(C)
    assert D.nrows()==3
    R0=prim(D*A*D.transpose())
    gp.setrand(state)
    v=rational_solve(R0,extra)
    assert v
    rows=[[L(row[j],row[j+3]) for j in range(3)] for row in D.tolist()]
    u=[dot(v,col) for col in zip(*rows)]
    assert gram([u],F)[0][0]==0
    sol=[dot(list(map(M,u)),col) for col in zip(*X)]
    assert any(t!=0 for t in sol) and gram([sol],P)[0][0]==0
    return sol

def projective(C):
    assert C[0]!=0
    I=integral([[w for z in C for w in flat(z*ct)] for ct in (M(1),M(r),e,e*r)])
    row=saturate(I).tolist()[0]
    sol=[pack(row[i:i+4]) for i in range(0,len(row),4)]
    assert sol[0]!=0 and all(x*sol[0]==y*C[0] for x,y in zip(C,sol))
    return [list(map(str,flat(x))) for x in sol]
