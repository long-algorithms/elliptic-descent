"""Recover a norm preimage over a quadratic tower from two base-field witnesses.

Use coefficients in an exact field of characteristic different from two.
D, d and D*d must be nonsquares. The caller verifies these field hypotheses.
No number-field library or enumeration is required for this identity.
"""


def norm(x, d):
    a, b = x
    return a*a - d*b*b


def multiply(x, y, d):
    a, b = x
    c, f = y
    return (a*c + d*b*f, a*f + b*c)


def first(D, d, target, witness):
    """Return the second multiplier, choosing a usable sign for xi."""
    n = norm(target, D)
    if n == 0 or norm(witness, d) != n:
        raise ValueError("invalid first norm witness")
    a, _ = target
    x, y = witness
    if a+x == 0:
        x = -x
    s = (a+x)*2
    if s == 0:
        raise ValueError("degenerate field or target")
    return s, (x, y)


def recover(D, d, target, witness, U, V):
    """Return (P,Q) in M(sqrt(D)) such that P^2-d Q^2 is target.

    target, P and Q use coordinates on 1, sqrt(D). The first witness and U
    use 1, sqrt(d), and V uses 1, sqrt(D*d). The witness equation for U,V
    is norm(U,d) = s*norm(V,D*d) with s as returned by first().
    """
    s, (x, y) = first(D, d, target, witness)
    den = norm(U,d)
    if den == 0 or den != s*norm(V,D*d):
        raise ValueError("invalid second quadratic witness")
    a,b = target
    u,v = U
    h,k = V
    # Expand (target + x + y*sqrt(d)) * V * conjugate(U) / norm(U).
    A = ((a+x)*h, b*h+d*y*k)
    B = (y*h+D*b*k, (a+x)*k)
    P = tuple((l*u - d*r*v)/den for l,r in zip(A,B))
    Q = tuple((r*u - l*v)/den for l,r in zip(A,B))
    result = tuple(l-d*r for l,r in zip(multiply(P,P,D),multiply(Q,Q,D)))
    if result != tuple(target):
        raise ArithmeticError("final norm check failed")
    return P,Q


def test():
    from fractions import Fraction as F
    D,d = F(2),F(3)
    for i in range(-3,4):
        for j in range(-3,4):
            # Start with (2+i*z)+(j+z)*e and take its two relative norms.
            C = (D*i*i+4-d*(j*j+D), 4*i-2*d*j)
            W = (4-D*i*i+d*(j*j-D), 4*j-2*D*i)
            s,_ = first(D,d,C,W)
            assert s == -8
            # Z/W0 = 4-2*z*e. Its inverse is (4+2*z*e)/s.
            assert recover(D,d,C,W,(s,F(0)),(4,2)) == ((2,i),(j,1))
            recover(D,d,C,W,(2*s,s),(4,2))
    # Sign correction when the first choice would give zero.
    assert first(D,d,(F(1),F(0)),(-1,0))[0] == 4
    try:
        recover(D,d,(F(13),F(6)),(-17,-8),(1,0),(4,2))
    except ValueError:
        return
    raise AssertionError("accepted an invalid second witness")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    test()
