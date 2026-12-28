"""Check and reconstruct the final multipliers over the quadratic base."""
from check_reduce2 import K,L,q,read
from trace12 import alpha
from recover_point12 import solve,integral,R

def parse(z):
    return L(*[K(*x) for x in z])

def check(scale,reconstruct=False):
    a=K(*read("bar2_12")[str(scale)]["beta"])/K(alpha(scale))
    doc=read("lastnorm12")[str(scale)]
    lam=parse(doc["lam"])
    assert a!=0 and lam.norm()==a
    if reconstruct:
        t=K(*doc["target"])
        v=parse(doc["v"])
        assert v.norm()*a==t
        diag=[q*t,-t,-q]
        U=[[K(*row[i:i+2]) for i in (0,2,4)] for row in doc["plane"]]
        G=[[sum(x*y*d for x,y,d in zip(A,B,diag,strict=True)) for B in U] for A in U]
        assert all(not a.b for row in G for a in row)
        A,_=integral(R([[a.a for a in row] for row in G]))
        assert A.det()!=0
        z=solve(A,[])
        x,y,w=[d*sum(a*b for a,b in zip(z,c,strict=True)) for d,c in zip(diag,zip(*U))]
        assert w and x*x-q*y*y==t*w*w
        assert (L(x/w,y/w)/v).norm()==a
    return lam

if __name__=="__main__":
    if not __debug__:raise RuntimeError("enable assertions")
    for scale in read("eighth_12")["options"]:
        check(scale,True)
        print(scale,"verified and reconstructed the final norm solution")
