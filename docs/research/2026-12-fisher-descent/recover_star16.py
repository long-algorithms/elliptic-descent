"""Recover the first quadratic-field descent. See STAR16.md for the independent proof."""
from star16 import Q,L,first,beta,r,l,o,k,j,delta,contents,read
from quartic9 import IJ,mons,key
from sympy import sqrt_mod,primerange
from flint import fmpz,nmod_mat
from itertools import product
from math import prod,lcm
from functools import lru_cache
import json
from cypari2 import Pari
gp=Pari()
gp.allocatemem(256*1024**2,silent=True)
@lru_cache(None)
def source():
    return first()
def mon(X,n):return [prod(X[i] for i in ii) for ii in mons(n)]
def dot(a,b):return sum(x*y for x,y in zip(a,b,strict=True))
def points(p):
    F,G=o["F"],o["G"]
    for i in range(p):
        for h in range(p):
            X=[1,i,h,0]
            a,b=[row[3]+i*row[6]+h*row[8] for row in (F,G)]
            D=a*G[9]-b*F[9]
            if not D%p:continue
            m=mon(X,2)
            X[3]=(dot(G,m)*F[9]-dot(F,m)*G[9])*pow(D,-1,p)%p
            m=mon(X,2)
            if dot(F,m)%p or dot(G,m)%p:continue
            w2=dot(o['f'],m)*pow(o['m'],-1,p)%p
            if not w2:continue
            for w in sqrt_mod(w2,p,all_roots=True):
                yield X,w
def lift(x,t,m):
    y=fmpz(t)
    for _ in range(20):
        u=(y-(y*y-x)*pow(2*y,-1,m))%m
        if u==y:return u
        y=u
    raise ArithmeticError
def prepare(p,N,seed=None):
    mod=fmpz(p)**N
    inv=lambda u:pow(fmpz(u),-1,mod)
    @lru_cache(None)
    def red(x):
        y=Q(x)
        return fmpz(y.numerator)*inv(y.denominator)%mod
    root=lambda x:lift(x,sqrt_mod(x,p),mod)
    h0,h1=root(k),root(j)
    sm,A,B=source()
    def K(x,s):return (red(x.a)+s*red(x.b))%mod
    def parse(x,s):return (red(Q(*x[0]))+s*red(Q(*x[1])))%mod
    def split(A,s):return [[K(t.x,s),K(t.y,s)] for t in A]
    b0,b1,C=map(red,beta)
    c6=C*C*inv(b0*b0-k*b1*b1)%mod
    mu=red(r["mu"][2])
    pair=lambda x,t:(red(x[0])+t*red(x[1]))%mod
    YT=[[red(x) for x in row] for row in zip(*l["transfer"])]
    l0=list(map(red,l['l0']))
    def pencil(s):
        S=[[pair(z,s) for z in row] for row in read("pair9_16_1")[0]]
        ll=[pair(z,s) for z in read("line_16_1")]
        return ll,[[sum(ll[h]*S[key(i,h)][t] for h in range(4))%mod for t in range(8)] for i in range(4)]
    pens=list(map(pencil,[h1,-h1]))
    def linear(z,xy):return dot(z,xy)%mod
    models=[]
    for s in [h0,-h0]:
        models.append(([K(z,s) for z in sm],[K(z,-s) for z in sm],split(A,s),split(B,s),K(delta,s)))
    def evalp(X,w0,v0):
        F,G=o["F"],o["G"]
        X=list(map(fmpz,X))
        for _ in range((N-1).bit_length()):
            def der(row):
                return [sum(t*((i==h)*X[z]+(z==h)*X[i]) for t,(i,z) in zip(row,IJ)) for h in (2,3)]
            (a,b),(c,d)=map(der,(F,G))
            u=inv(a*d-b*c)
            y,z=[dot(row,mon(X,2)) for row in (F,G)]
            X[2]=(X[2]-u*(d*y-b*z))%mod
            X[3]=(X[3]-u*(a*z-c*y))%mod
        m=mon(X,2)
        w=lift(dot(o['f'],m)*inv(o["m"])%mod,w0,mod)
        x0,y0=[[parse(x,h0) for x in o[t]] for t in ("cross","L")]
        x1,y1=[[parse(x,-h0) for x in o[t]] for t in ("cross","L")]
        v2=(dot(x0,m)+w*dot(y0,X))*(dot(x1,m)+w*dot(y1,X))*inv(c6)%mod
        if v0 is None:
            if v2==0:return
            v0=sqrt_mod(int(v2),p)
            if v0 is None:return
        v=lift(v2,v0,mod)
        Y0=[dot(col,m)%mod for col in YT]
        Y=[sum(l0[h]*Y0[key(i,h)] for h in range(4))*inv(w)%mod for i in range(4)]
        z7=(dot(map(red,r["A"]),mon(X,4))+w*dot(map(red,r["B"]),mon(X,3)))%mod
        n0=2*C*v*inv(w)%mod
        n1=2*mu*z7*inv(v*w)%mod
        if (n0*n1)%p==0:return
        (ll,mat),(other,mat2)=pens
        u=[linear(row,Y+X) for row in mat]
        u1=[linear(row,Y+X) for row in mat2]
        M1=dot(ll,u)%mod
        assert (M1*dot(other,u1)-n1*n1)%mod==0
        def output(a0):
            m0,m1,AA,BB,dd=a0
            ma=linear(m0,X+Y)
            mb=linear(m1,X+Y)
            assert (ma*mb-n0*n0)%mod==0
            A0,A1=[linear(row,X+Y) for row in zip(*AA)]
            B0,B1=[linear(row,X+Y) for row in zip(*BB)]
            ev=((A0*A0-dd*A1*A1)*inv(ma)+(B0*B0-dd*B1*B1)*inv(mb))%mod
            odd=2*(A0*B0-dd*A1*B1)*inv(n0)%mod
            return (ev+odd)*M1%mod
        rhs=list(map(output,models))
        t=M1*inv(n1)%mod
        row=[(a-t*b)%mod for a,b in zip(u,u1)]+[(a+t*b)*h1%mod for a,b in zip(u,u1)]
        return row,rhs,v0
    pts=[]
    for X,w,v in (seed if seed else ((X,w,None) for X,w in points(p))):
        try:data=evalp(X,w,v)
        except ValueError:
            if seed:raise
            continue
        if not data:continue
        row,rhs,v=data
        if any(x%p==0 for x in rhs):continue
        pts.append(((X,w,v),row,rhs))
        if len(pts)==16:break
    return pts


p=137
def start():
    pts=prepare(p,1)
    A=nmod_mat([list(map(int,z[1])) for z in pts],p)
    sel=[]
    for i in range(16):
        J=nmod_mat([list(map(int,pts[t][1])) for t in sel+[i]],p)
        if J.rank()>len(sel):sel.append(i)
        if len(sel)==8:break
    seed=[pts[i][0] for i in sel]
    out=[]
    for h in (0,1):
        c=[int(t[2][h]) for t in pts]
        r0=[int(sqrt_mod(c[i]*pow(c[sel[0]],-1,p),p)) for i in sel]
        systems=[]
        for signs in product((1,-1),repeat=7):
            z=[x*y%p for x,y in zip((1,)+signs,r0)]
            v=A*J.inv()*nmod_mat([[t] for t in z],p)
            if all((int(v[i,0])**2*c[sel[0]]-c[i])%p==0 for i in range(16)):
                systems.append(z)
        print("roots",h,len(systems),sel,flush=True)
        assert len(systems)==1
        out.append(systems[0])
    return seed,out
def solve(A,m):
    A=[row[:] for row in A]
    for i in range(8):
        j=next(j for j in range(i,8) if A[j][i]%p)
        A[i],A[j]=A[j],A[i]
        w=pow(A[i][i],-1,m)
        A[i]=[v*w%m for v in A[i]]
        for j in range(8):
            if i==j:continue
            w=A[j][i]
            A[j]=[(x-w*y)%m for x,y in zip(A[j],A[i])]
    return [r[8:] for r in A]
def recover(N):
    seed,roots=start()
    pts=prepare(p,N,seed)
    mod=fmpz(p)**N
    H=[]
    for h in [0,1]:
        v=[z[2][h] for z in pts]
        inv=pow(v[0],-1,mod)
        H.append([lift(x*inv%mod,r,mod) for x,r in zip(v,roots[h])])
    X=solve([z[1]+[a,b] for z,a,b in zip(pts,*H)],mod)
    r=lift(k,sqrt_mod(k,p),mod)
    def rr(x):
        t=gp.bestappr(gp.Mod(int(x%mod),int(mod)))
        assert t.type()!="t_VEC"
        return str(t)
    def coeff(x,y):return [rr((x+y)*pow(2,-1,mod)),rr((x-y)*pow(2*r,-1,mod))]
    u=[row[0] for row in X]
    v=[row[1] for row in X]
    cc=[pow(pts[0][2][h],-1,mod) for h in [0,1]]
    # The normalization at a p-adic point is not global. Fix a rational coordinate instead.
    i=next(i for i in range(8) if u[i]%p and v[i]%p)
    U,V=pow(u[i],-1,mod),pow(v[i],-1,mod)
    return {"W":[[coeff(u[i]*U,v[i]*V),coeff(u[i+4]*U,v[i+4]*V)] for i in range(4)],"c":coeff(cc[0]*U*U,cc[1]*V*V)}

from flint import fmpq_mat as R,fmpz_mat as Z
from math import lcm
import json
from plane16 import strip
def normalize(doc):
    W=[L(*z) for row in doc["W"] for z in row]
    c=L(*doc["c"])
    mat=R([[a for z in W for a in ([z.a,z.b] if i==0 else [k*z.b,z.a])] for i in range(2)])
    assert W[0]==1
    for i in range(2,16):
        u,v=mat[0,i],mat[1,i]
        D=lcm(int(u.denominator),int(v.denominator))
        if D==1:continue
        A,B=Z([[int(u*D)],[int(v*D)],[D]]).hnf(transform=True)
        mat=R(Z([row[:2] for row in B.tolist()[1:]]).lll())*mat
    S=Z([[int(x) for x in row] for row in mat.tolist()]).lll()
    assert all(x.denominator==1 for x in mat.entries())
    m=L(*S.tolist()[0][:2])
    assert m
    z=[(x*m).save() for x in W]
    return {'W':[[z[i],z[i+1]] for i in range(0,8,2)],'c':(c*m*m).save()}

def multiplier(doc):
    import conic_tower as ct
    from plane16 import base
    s=read("norm16")["solution"][2]
    w=ct.pack(s)
    a=ct.L(*doc["c"])*j/contents()
    b=a/w.norm()
    d=ct.d
    F=[[x if i==h else ct.L(0) for h in range(3)] for i,x in enumerate([(d*b).inv(),-b.inv(),-d.inv()])]
    G=ct.trace(F,ct.r)
    U,V=[ct.integral(ct.part(G,i)) for i in (0,1)]
    support=base.copy()
    n=b.a*b.a-k*b.b*b.b
    for x in [d.a.denominator,d.b.denominator,b.a.denominator,b.b.denominator,n.numerator,n.denominator]:
        for p0,_ in ct.gp.factor(abs(int(x))).python():
            if p0 not in support:support.append(p0)
    for z in support:
        if z>1000:ct.gp.addprimes(z)
    extra=lambda x:ct.discard(x,support)
    assert extra(V.det())==1
    state=ct.gp.getrand()
    Y=ct.big(V)
    assert Y.nrows()==3
    J=ct.prim(Y*U*Y.transpose())
    ct.gp.setrand(state)
    v=ct.rational_solve(J,extra)
    assert v
    rows=[[ct.L(row[i],row[i+3]) for i in range(3)] for row in Y.tolist()]
    u=[dot(v,col) for col in zip(*rows)]
    assert ct.gram([u],F)[0][0]==0 and u[2]
    h=ct.M(u[0]/u[2],u[1]/u[2])*w
    assert h.norm()==a
    return [h.a.save(),h.b.save()]

if __name__=="__main__":
    if not __debug__:raise RuntimeError("enable assertions")
    data=normalize(recover(8192))
    data["multiplier"]=multiplier(data)
    with open("star_16_replay.json","w") as f:json.dump(data,f,indent=1)
    print("same as archive",data==read("star_16"))
