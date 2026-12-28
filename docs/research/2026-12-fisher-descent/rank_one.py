"""Find a symmetric rank-one representative modulo a pencil, over an exact field.

Use full square matrices with field elements supporting +, -, *, / and equality
with 0. Over the rationals use Fraction, not float. A singular chart raises an
exception and says nothing about other charts.
"""
from itertools import combinations


def solve_left(H,J):
    """Return J times the inverse of H using row operations."""
    n = len(H)
    T = [list(r)+[r[0]*0+int(i==j) for j in range(n)] for i,r in enumerate(H)]
    for i in range(n):
        h = next((j for j in range(i,n) if T[j][i]!=0),None)
        if h is None:
            raise ValueError("singular pencil direction")
        T[i],T[h] = T[h],T[i]
        T[i] = [x/T[i][i] for x in T[i]]
        for j in range(n):
            if i!=j:
                T[j] = [x-y*T[j][i] for x,y in zip(T[j],T[i])]
    return [[sum(J[i][h]*T[h][n+j] for h in range(n)) for j in range(n)]
            for i in range(n)]


def rank_one(T,H,J):
    """Return x,y with T+xH+yJ of rank one, in the rank-two skew chart."""
    n = len(T)
    if n<3 or any(len(A)!=n or any(len(v)!=n for v in A) for A in (T,H,J)):
        raise ValueError("expected equal square matrices of size at least three")
    pairs = list(combinations(range(n),2))
    if any(A[i][j]!=A[j][i] for A in (T,H,J) for i,j in pairs):
        raise ValueError("expected symmetric matrices")
    K = solve_left(H,J)
    def dot(u,v):
        return sum(x*y for x,y in zip(u,v))
    C = [[dot(T[j],K[i])-dot(T[i],K[j]) for j in range(n)] for i in range(n)]
    pivot = next(((i,j) for i,j in pairs if C[i][j]!=0),None)
    if pivot is None:
        raise ValueError("zero skew matrix")
    r,s = pivot
    # The columns of an adjugate of a three-row skew submatrix give
    # kernel vectors in the rank-two case. Check membership explicitly.
    W = []
    for i in range(n):
        if i in pivot:
            continue
        v = [C[r][s]*0]*n
        v[r],v[s],v[i] = C[s][i],C[i][r],C[r][s]
        if any(dot(row,v)!=0 for row in C):
            raise ValueError("skew rank exceeds two")
        W.extend((dot(h,v),dot(j,v),-dot(t,v)) for h,j,t in zip(H,J,T))
    for (a,b,c),(u,v,w) in combinations(W,2):
        d = a*v-b*u
        if d!=0:
            x,y = (c*v-b*w)/d,(a*w-c*u)/d
            break
    else:
        raise ValueError("underdetermined kernel equations")
    L = [[t+x*h+y*j for t,h,j in zip(*rows)] for rows in zip(T,H,J)]
    k = next((i for i in range(n) if L[i][i]!=0),None)
    if k is None or any(L[k][k]*L[i][j]!=L[i][k]*L[k][j]
                        for i in range(n) for j in range(i,n)):
        raise ValueError("candidate fails rank-one check")
    return x,y


def test():
    from fractions import Fraction as Q
    import random
    rand = random.Random(765)
    count=0
    for n in (3,4,5,6):
        for _ in range(32):
            def draw():
                return Q(rand.randrange(-25,26),rand.randrange(1,10))
            def symmetric():
                A = [[draw() for _ in range(n)] for _ in range(n)]
                return [[A[i][j]+A[j][i] for j in range(n)] for i in range(n)]
            H,J = symmetric(),symmetric()
            a,b = draw(),draw()
            r = [draw() for _ in range(n)]
            T = [[r[i]*r[j]-a*H[i][j]-b*J[i][j] for j in range(n)] for i in range(n)]
            assert rank_one(T,H,J)==(a,b)
            count+=1
    print("exact rank-one recoveries",count)
    try:
        rank_one(H,H,J)
    except ValueError as e:
        assert str(e)=="zero skew matrix"
    else:
        raise AssertionError("degenerate case accepted")


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError
    test()
