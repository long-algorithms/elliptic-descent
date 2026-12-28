"""Standalone rational-fraction cross-check. No PARI, FLINT or solver imports."""
from itertools import combinations_with_replacement
from restrictions16 import Q, read, data, times, add

def check():
    _,T,mul=data()
    v=[tuple(map(Q,row)) for row in read("point16")]
    assert len(v)==4 and any(any(row) for row in v)
    assert times(9344499910278226296575941,v[0])==times(22682697053963771572421418,v[1])
    def dot(x,y):
        result=(0,0,0,0)
        for a,b in zip(x,y,strict=True):
            result=add(result,mul(a,b))
        return result
    def value(x):
        return dot(x,[dot(row,x) for row in T])
    assert not any(value(v))
    for i in range(4):
        for j in range(4):
            test=v[:]
            test[i]=add(v[i],tuple(int(t==j) for t in range(4)))
            assert any(value(test))
    # restrictions16.data scales the original pencil member by eta.
    from restrictions16 import L
    fixed=read("pencil9_16")["0"]
    g=tuple(map(Q,fixed["fixed"][1]))
    h=L(L((0,1),(8,1)),(12,1))
    gamma=[mul(g+(0,0),dot(row,v)) for row in T]
    assert any(any(z) for z in gamma)
    R=[tuple(map(Q,z)) for z in read("rank_two16")]
    S=read("pair9_16_0")[0]
    pairs=list(combinations_with_replacement(range(4),2))
    h2=L(h,h)+(0,0)
    for c in range(8):
        left=right=(0,0,0,0)
        for s,t,(i,j) in zip(S,R,pairs,strict=True):
            x,y=map(Q,s[c])
            left=add(left,mul(times(1+(i!=j),(x,y,0,0)),t))
            right=add(right,mul(times(1+(i!=j),(x,-y,0,0)),mul(gamma[i],gamma[j])))
        assert mul(h2,left)==right
    record=read("norm16")
    vec=[tuple(map(Q,z)) for z in record["direction"]]
    c=tuple(map(Q,record["c"]))
    val=(0,0,0,0)
    for t,(i,j) in zip(R,pairs,strict=True):
        val=add(val,times(1+(i!=j),mul(t,mul(vec[i],vec[j]))))
    assert val==c and any(c)
    a,b,w=[tuple(map(Q,z)) for z in record["solution"]]
    E=tuple(Q(t) for row in fixed["factor"][2] for t in row)
    assert any(w) and mul(a,a)==add(mul(E,mul(b,b)),mul(c,mul(w,w)))
    print("Point, 16 perturbations, transfer, direction and norm solution checked")

if __name__=="__main__":
    if not __debug__:raise RuntimeError("enable assertions")
    check()
