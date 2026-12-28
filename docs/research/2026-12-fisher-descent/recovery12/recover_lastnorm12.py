"""Regenerate final quadratic scalars. Recovered code, pending full replay."""
import json
from math import gcd,isqrt,prod
from flint import fmpq_mat as R,fmpz_mat as Z
from scalar2_12 import K,L,fieldL,p,q,alpha,Q,read
from check_reduce2 import d
from check_star2_12 import second,normalize
from descend2_12 import multipliers
from rebuild_reduce2 import integral,dual
from rebuild_plane2 import par,isotropic
from rebuild_ternary12 import kernel
from recover_point12 import solve

def primitive(X):
    return kernel(kernel(X.transpose()).transpose())

def plane(G):
    X=primitive(isotropic(G))
    while X.ncols()<3:
        U=kernel(X.transpose()*G)
        V=U.transpose()*G*U
        _,T=V.hnf(transform=True)
        J=U*Z(T.tolist()[:V.rank()]).transpose()
        v=par(J.transpose()*G*J).qfsolve()
        if v.type()=="t_COL":v=p.Mat(v)
        assert v.type()=="t_MAT"
        B=J*Z(v.python())
        X=primitive(Z([a+b for a,b in zip(X.tolist(),B.tolist())]))
        assert X.transpose()*G*X==Z(X.ncols(),X.ncols())
    return X

def shorten(z):
    V=R([[a for x in z for a in ((x*y).a,(x*y).b)] for y in [K(1),K(0,1)]])
    U,F=dual(V)
    _,A=F.lll(transform=True)
    t=K(*(R(A)*U).tolist()[0])
    return [t*y for y in z]

def recover(s,mu,coeff):
    nf,emb,rev=fieldL()
    x=[(mu*t).a for t in coeff]
    S=[L(*[K(*a) for a in row]) for row in read("star2_12")["coeff"]]
    I=None
    for t in x+S:
        a=emb(t)
        I=p.idealhnf(nf,a) if I is None else p.idealadd(nf,I,a)
    beta=K(*read('bar2_12')[str(s)]['beta'])/K(alpha(s))
    den=(beta.a**2-d*beta.b**2).denominator
    m=int(list(p.factor(int(den),100000)[0])[-1])
    J=p.idealadd(nf,p.idealnumden(nf,I)[1],m)
    v=rev(p.nfbasistoalg(nf,p.idealmin(nf,J)))
    w=v.norm()*beta
    N=p.nfinit(p('x^2')-d)
    r=p.Mod(p('x'),N[0])
    ek=p(str(w.a))+r*p(str(w.b))
    t0=p.nfbasistoalg(N,p.idealredmodpower(N,ek,2))
    t=K(*[Q(str(t)) for t in p.lift(t0).Vecrev(2)])
    v,w=v*L(t),t*t*w
    g=gcd(int(w.a.numerator),int(w.b.numerator))
    m=prod(int(a)**(int(b)//2) if int(a).bit_length()<=60 else isqrt(int(a))**int(b)
           for a,b in zip(*p.factor(g,100000)))
    if g%(m*m):
        m=prod(int(a)**(int(b)//2) for a,b in zip(*p.factor(g)))
    v,w=v/m,w/(m*m)
    assert v.norm()*beta==w
    T=[q*w,-w,-q]
    F,G=[integral(R([[getattr(z*t0*a,k) if i==j else Q(0)
          for j,_ in enumerate(T) for a in (K(1),K(0,1))]
          for i,z in enumerate(T) for t0 in (K(1),K(0,1))]))[0] for k in ('b','a')]
    U=plane(F)
    assert U.ncols()==3 and U.transpose()*F*U==Z(3,3)
    A=U.transpose()*G*U
    r=solve(A,[])
    z=[sum(K(a,c)*t for a,c,t in zip(f,g,r))
       for f,g in zip(U.tolist()[::2],U.tolist()[1::2])]
    a,c,t=shorten([u*r for u,r in zip(z,T)])
    assert t and a*a-q*c*c==w*t*t
    lam=L(a/t,c/t)/v
    assert lam.norm()==beta
    return dict(lam=lam.save(),v=v.save(),target=w.save(),plane=U.transpose().tolist())

if __name__=="__main__":
    if not __debug__:raise RuntimeError("enable assertions")
    b,g,_=normalize()
    coeff=second(b,g)
    ans={str(s):recover(s,mu,coeff) for s,mu in multipliers()}
    with open("lastnorm_replay.json","w") as f:json.dump(ans,f,indent=1,default=int)
