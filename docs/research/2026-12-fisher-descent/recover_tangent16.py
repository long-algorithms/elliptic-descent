"""Optional regeneration from the first plane and the two recorded searches."""
import json
import sys
from conic_tower import (M,L,pack,flat,solve_conic,projective,Z,gp,fmpz)
from plane16 import base,read,strip,model,m,n,det,normL,normM
from space16 import setup
from math import gcd,lcm

def point():
    P=[[pack(list(map(str,z))) for z in row] for row in setup()]
    q=strip(normL(normM(det(model(m,n)))).numerator)
    Y=Z([list(map(int,row)) for row in read("space16")])
    v=solve_conic(P,Y,base+[q,9829],False,-1108,0,78268)
    P=projective([v[2]*m,v[2]*n,v[0],v[1]])
    return P if int(P[0][0])<0 else [[str(-int(x)) for x in row] for row in P]

def norm(z):
    q=z.norm()
    return q.a*q.a-14595*q.b*q.b

def direction():
    from check_transfer16 import verify
    from flint import fmpq_mat as R
    _,_,_,E,RR,ZZ,_=verify()
    # Convert to this module's tower.
    E=pack(flat(E))
    RR,ZZ=([pack(flat(t)) for t in row] for row in (RR,ZZ))
    a=RR[0]
    r=M(L(0,1))
    e=M(0,1)
    basis=[M(1),r,e,e*r]
    A=R([flat(RR[i]*b)+flat(ZZ[i]*b) for i in range(4) for b in basis])
    den=lcm(*(int(x.denominator) for x in A.entries()))
    D=Z([[int(x*den) for x in row] for row in A.tolist()])
    g=gcd(*map(int,D.entries()))
    D=D/g
    print("size",max(x.bit_length() for x in D.entries()))
    H,N=D.hnf(transform=True)
    assert H.rank()==8
    K=Z(N.tolist()[8:]).lll()
    W,U=Z(H.tolist()[:8]).lll(transform=True)
    print("reduced",max(x.bit_length() for x in W.entries()))
    V=U*Z(N.tolist()[:8])
    T=R(V*K.transpose())*R(K*K.transpose()).inv()
    B=Z([[(2*t.numerator+t.denominator)//(2*t.denominator) for t in row] for row in T.tolist()])
    V=V-B*K
    assert V*D==W
    print("direction",max(x.bit_length() for x in V.entries()))
    vec=[]
    for row in V.tolist():
        s=[pack(row[j:j+4]) for j in range(0,16,4)]
        u=sum(RR[i]*s[i] for i in range(4))
        v=sum(ZZ[i]*s[i] for i in range(4))
        c=(u*u-E*v*v)/a
        vec.append((s,u,v,c))
    u,v=vec[:2]
    b=2*(u[1]*v[1]-E*u[2]*v[2])/a
    i=5
    c=u[3]+i*b+i*i*v[3]
    return E,c,[x+i*y for x,y in zip(u[0],v[0])]

def normalize():
    E,c,vec=direction()
    P=[[u if i==j else M(0) for j in range(3)]
       for i,u in enumerate([(E*c).inv(),-c.inv(),-E.inv()])]
    known=base+[32887]
    for x in [norm(c),norm(E)]:
        for v in [x.numerator,x.denominator]:
            for p,h in gp.factor(abs(int(v))).python():
                if p not in known:known.append(p)
    v=solve_conic(P,None,known,True,133,2,359953)
    assert v[0]*v[0]-E*v[1]*v[1]==c*v[2]*v[2]
    def enc(x):return list(map(str,flat(x)))
    return dict(direction=list(map(enc,vec)),c=enc(c),i=5,solution=projective(v))

if __name__=="__main__":
    if not __debug__:raise RuntimeError("enable assertions")
    name=sys.argv[1]
    result={"point16":point,"norm16":normalize}[name]()
    with open(name+"_replay.json","w") as f:json.dump(result,f,indent=1)
    print(name,"same as archive",result==read(name))
