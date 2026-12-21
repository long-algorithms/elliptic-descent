import random
from itertools import product
from math import prod
from core import kernel, quotient_kernel_order, sha_certificate

rng=random.Random(20261221)
count=0
for p,k in [(2,1),(2,2),(2,3),(3,1),(3,2),(5,1)]:
    q=p**k
    for n in range(1,4):
        for m in range(4):
            for _ in range(20):
                a=[[rng.randrange(-q,q) for _ in range(n)] for _ in range(m)]
                g=kernel(a,n,p,k)
                actual={tuple(sum(c*v[i] for c,(v,o) in zip(cs,g))%q for i in range(n)) for cs in product(*(range(o) for _,o in g))}
                expected={x for x in product(range(q),repeat=n) if all(sum(v*w for v,w in zip(row,x))%q==0 for row in a)}
                assert actual==expected
                assert len(actual)==prod(o for _,o in g)
                count+=1
print('modular kernels checked by exhaustive enumeration:',count)
# H^1(C_m, Z/q) with a scalar action, via the norm relation and coboundary.
cyclic=0
for p,k in [(2,3),(3,2),(5,2)]:
    q=p**k
    for m in range(1,13):
        for u in range(q):
            if pow(u,m,q)!=1: continue
            norm=sum(pow(u,j,q) for j in range(m))%q
            assert quotient_kernel_order([[norm]],1,[[u-1]],p,k)==sum(norm*x%q==0 for x in range(q))//len({(u-1)*x%q for x in range(q)})
            cyclic+=1
print('cyclic cohomology quotients:',cyclic)
# Synthetic finite abelian group profiles, not elliptic-curve computations.
profiles=0
for p in (2,3,5):
    for r in range(4):
        for tor in [(),(1,),(2,),(1,3)]:
            for sha in [(),(1,),(2,2),(1,1,4,4),(3,5,5)]:
                s=[];t=[]
                for k in range(1,max(sha,default=0)+2):
                    t.append(p**sum(min(k,x) for x in tor))
                    s.append(t[-1]*p**(r*k+sum(min(k,x) for x in sha)))
                    out=sha_certificate(p,s,t,r)
                    if k<=max(sha,default=0): assert out is None
                    else:
                        assert out['rank']==r and out['sha_p_power_exponent']==max(sha,default=0)
                        assert out['sha_invariant_exponents']==tuple(sorted(sha))
                if r: assert sha_certificate(p,s,t,r-1) is None
                profiles+=1
print('synthetic Sha profiles:',profiles)
# Long plateaux are not certificates, even with known rank zero.
assert sha_certificate(2,[4,16,64],[1,1,1],0) is None
try: sha_certificate(2,[2,8],[1,1],0)
except ValueError: pass
else: raise AssertionError('increasing slope accepted')
print('negative controls passed')
from core import cocycle_relations
# C4 on Z/8 via multiplication by 3, and on a rank-two module.
A=[[[3]]]; R,B=cocycle_relations(A,A,[[1,1,1,1]],2,3)
assert quotient_kernel_order(R,1,B,2,3)==2
# Klein four acting trivially: H^1=Hom(C2 x C2, (Z/8)^2), order 16.
I=[[1,0],[0,1]]
R,B=cocycle_relations([I,I],[I,I],[[1,1],[2,2],[1,2,-1,-2]],2,3)
assert quotient_kernel_order(R,4,B,2,3)==16
# C2 acts by swapping two coordinates in Z/4; H^1 vanishes.
A=[[0,1],[1,0]]
R,B=cocycle_relations([A],[A],[[1,1]],2,2)
assert quotient_kernel_order(R,2,B,2,2)==1
print('presentation-derived relation tests passed')
