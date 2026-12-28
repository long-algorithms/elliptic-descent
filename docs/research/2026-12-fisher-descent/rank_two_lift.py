"""Lift a transverse rank-two point on an affine plane of symmetric 4 by 4 matrices.

Rows of D correspond to 00,01,02,03,11,12,13,22,23,33. Each row holds
constant, first and second coefficients. The residue characteristic p must
be an odd prime. The output consists of ten matrix entries modulo p**k.
"""
from itertools import combinations
from flint import fmpz as Z


def key(i,j):
    if i>j:
        i,j = j,i
    return i*(7-i)//2+j


def record(D, i, j, m):
    return [(u + i*v + j*w) % m for u,v,w in D]


def equations(r, m):
    a,b,c = r[0],r[1],r[4]
    return [((a*c-b*b)*r[key(i,j)]-r[i]*(c*r[j]-b*r[key(1,j)])
             -r[key(1,i)]*(a*r[key(1,j)]-b*r[j])) % m
            for i,j in [(2,2),(2,3),(3,3)]]


def newton(D, i, j, p, k):
    t = 1
    while t < k:
        t = min(2*t,k)
        m = Z(p)**t
        E = [[x%m for x in row] for row in D]
        def f(u,v):
            return equations(record(E,u,v,m),m)
        # Central difference corrected for the homogeneous cubic.
        def deriv(h,l):
            a,b = f(i+h,j+l), f(i-h,j-l)
            c = equations([h*r[1]+l*r[2] for r in E],m)
            return [((x-y)*((m+1)//2)-z)%m for x,y,z in zip(a,b,c)]
        U,V,W = deriv(1,0),deriv(0,1),f(i,j)
        for a,b in combinations(range(3),2):
            det = U[a]*V[b]-U[b]*V[a]
            if det%p:
                d = pow(det,-1,m)
                i = (i+(V[a]*W[b]-V[b]*W[a])*d)%m
                j = (j+(U[b]*W[a]-U[a]*W[b])*d)%m
                break
        else:
            raise ValueError("singular tangent")
        assert not any(f(i,j))
    return record(D,i,j,Z(p)**k)


def lift(D, i, j, p, k):
    """Check the initial chart, lift, and verify all three Schur equations."""
    if not __debug__:
        raise RuntimeError("enable assertions")
    p, k = int(p), int(k)
    if k < 1 or p < 3 or p%2 == 0 or not Z(p).is_prime():
        raise ValueError("need an odd prime and a positive exponent")
    if len(D) != 10 or any(len(row) != 3 for row in D):
        raise ValueError("expected a 10 by 3 array")
    D = [[Z(t) for t in row] for row in D]
    i, j = Z(i)%p, Z(j)%p
    r = record(D,i,j,p)
    if not (r[0]*r[4]-r[1]*r[1])%p:
        raise ValueError("singular leading block")
    if any(equations(r,p)):
        raise ValueError("incorrect residue solution")
    out = newton(D,i,j,p,k)
    assert not any(equations(out,Z(p)**k))
    return out


def test():
    # R = xx^t + yy^t with the leading block equal to the identity.
    # Vary entries 22 and 33, both with unit derivatives.
    p = 101
    x = [1,0,107,-8123]
    y = [0,1,221,-1109]
    R = [x[i]*x[j]+y[i]*y[j] for i in range(4) for j in range(i,4)]
    D = [[a,0,0] for a in R]
    D[7] = [0,1,0]
    D[9] = [0,0,1]
    for k in (1,2,7,16):
        assert lift(D,R[7],R[9],p,k) == [a%p**k for a in R]
    # Both leading diagonal entries vary, so cubic correction is essential.
    # Take the true parameter very far from the initial residue.
    prime = 103
    t, u = 2**280+143, 3**180-117
    E = [[a,0,0] for a in R]
    for pos,delta in ((0,1),(4,1),(7,2),(9,2)):
        param,axis = (t,1) if pos in (0,7) else (u,2)
        E[pos][axis] = delta
        E[pos][0] -= delta*param
    assert lift(E,t,u,prime,61) == [a%prime**61 for a in R]
    D[8][0] += p
    try:
        lift(D,R[7],R[9],p,2)
    except AssertionError:
        return
    raise AssertionError("inconsistent third equation passed")


if __name__ == "__main__":
    test()
