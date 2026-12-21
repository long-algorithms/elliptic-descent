"""Exact finite-module research kernels, not an arithmetic Selmer backend."""
from math import prod, isqrt


def prime(p):
    return p >= 2 and all(p % d for d in range(2, isqrt(p)+1))


def valuation(x, p, k):
    x %= p**k
    i = 0
    while i < k and x % p == 0:
        x //= p
        i += 1
    return i


def kernel(rows, cols, p, k):
    """Independent cyclic generator/order pairs for the kernel over Z/p^k."""
    if not prime(p) or k < 1 or cols < 0 or any(len(row)!=cols for row in rows):
        raise ValueError('invalid dimensions or prime power')
    q = p**k
    a = [[v % q for v in row] for row in rows]
    v = [[int(i == j) for j in range(cols)] for i in range(cols)]
    vals = []
    for t in range(min(len(a), cols)):
        w,i,j = min((valuation(a[i][j],p,k),i,j) for i in range(t,len(a)) for j in range(t,cols))
        if w == k: break
        a[t],a[i] = a[i],a[t]
        for mat in (a,v):
            for row in mat: row[t],row[j] = row[j],row[t]
        d = p**w
        u = pow(a[t][t]//d,-1,q)
        a[t] = [(u*x)%q for x in a[t]]
        for i in range(t+1,len(a)):
            c = a[i][t]//d
            a[i] = [(x-c*y)%q for x,y in zip(a[i],a[t])]
        for j in range(t+1,cols):
            c = a[t][j]//d
            for mat in (a,v):
                for row in mat: row[j] = (row[j]-c*row[t])%q
        vals.append(w)
    vals += [k]*(cols-len(vals))
    return [(tuple((v[i][j]*p**(k-w))%q for i in range(cols)),p**w) for j,w in enumerate(vals) if w]


def kernel_order(rows, cols, p, k):
    return prod(o for _,o in kernel(rows,cols,p,k))


def quotient_kernel_order(rows, cols, boundaries, p, k):
    """Order of ker(rows)/im(boundaries); columns of boundaries are generators."""
    q=p**k
    if len(boundaries)!=cols: raise ValueError('boundary dimension')
    dim=len(boundaries[0]) if cols else 0
    if any(len(b)!=dim for b in boundaries): raise ValueError('boundary dimension')
    if any(sum(r[i]*boundaries[i][j] for i in range(cols))%q for r in rows for j in range(dim)):
        raise ValueError('boundary outside kernel')
    image=q**dim//kernel_order(boundaries,dim,p,k)
    size=kernel_order(rows,cols,p,k)
    if size%image: raise ArithmeticError('not a subgroup')
    return size//image


def p_log(x,p):
    if x < 1: raise ValueError('not a positive power')
    n=0
    while x%p==0: x//=p; n+=1
    if x!=1: raise ValueError('not a power')
    return n


def sha_certificate(p, selmer_orders, torsion_orders, rank_lower):
    """Consecutive certified orders for levels 1,...,k and a proven rank lower bound.

    Return exact rank/exponent and p-primary invariant exponents only on a
    certified stopping event. None means no stopping event, not failure of Sha.
    No input arithmetic is certified by this function.
    """
    if not prime(p) or rank_lower < 0 or len(selmer_orders)!=len(torsion_orders):
        raise ValueError('invalid inputs')
    h=[0]+[p_log(s,p)-p_log(t,p) for s,t in zip(selmer_orders,torsion_orders)]
    slopes=[b-a for a,b in zip(h,h[1:])]
    if any(x<rank_lower for x in slopes) or any(a<b for a,b in zip(slopes,slopes[1:])):
        raise ValueError('inconsistent certified inputs')
    if rank_lower not in slopes: return None
    j=slopes.index(rank_lower)
    invariant_exponents=tuple(i+1 for i in range(j) for _ in range(slopes[i]-slopes[i+1]))
    return {'rank':rank_lower,'sha_exponent':p**j,'sha_p_power_exponent':j,
            'sha_invariant_exponents':invariant_exponents,'first_stop_level':j+1,
            'slopes':tuple(slopes)}


def cocycle_relations(actions, inverse_actions, relators, p, k):
    """Linear relations on cocycle values at presentation generators.

    Signed words use 1-based indices; actions must represent the presented
    group. This checks inverse and relator identities, not completeness of a
    supplied presentation or its correspondence to a Galois action.
    Returns (rows, boundaries) in generator-major coordinates.
    """
    if not prime(p) or k<1 or not actions or len(actions)!=len(inverse_actions):
        raise ValueError('invalid actions')
    q=p**k; d=len(actions[0]); g=len(actions)
    if d<1 or any(len(a)!=d or any(len(row)!=d for row in a) for a in [*actions,*inverse_actions]):
        raise ValueError('matrix dimensions')
    eye=[[int(i==j) for j in range(d)] for i in range(d)]
    def mul(a,b):
        return [[sum(a[i][l]*b[l][j] for l in range(d))%q for j in range(d)] for i in range(d)]
    if any(mul(a,b)!=eye or mul(b,a)!=eye for a,b in zip(actions,inverse_actions)):
        raise ValueError('not inverse actions')
    rows=[]
    for word in relators:
        pref=eye
        coef=[[0]*(g*d) for _ in range(d)]
        for x in word:
            if x==0 or abs(x)>g: raise ValueError('invalid generator')
            j=abs(x)-1
            if x>0:
                term=pref
                pref=mul(pref,actions[j]); sign=1
            else:
                pref=mul(pref,inverse_actions[j]); term=pref; sign=-1
            for a in range(d):
                for b in range(d): coef[a][j*d+b]=(coef[a][j*d+b]+sign*term[a][b])%q
        if pref!=eye: raise ValueError('relator action not identity')
        rows.extend(coef)
    boundaries=[[(a[i][j]-eye[i][j])%q for j in range(d)] for a in actions for i in range(d)]
    return rows,boundaries
