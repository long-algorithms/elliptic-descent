"""Verify the explicit tangent and transferred rank-two form for Fisher entry 16."""
from pencil9 import read, test
from quartic9 import Q, form_matrix, quadratic, IJ, key
from fibre9 import extension

def verify():
    i,j=16,0
    test(i,j)
    inp=read("dlfour16_1")
    L=quadratic(inp["D"])
    L.inv=lambda x:L(1)/x
    d=L(*[Q(*z) for z in inp["d"]])
    M=extension(L,d)
    h=read("pencil9_16")["0"]
    def bar(x):return L(x.a,-x.b)
    A,B=[form_matrix([L(*z) for z in row]) for row in read("pair9_16_0")[1]]
    lam=M(*[L(*z) for z in h["fixed"]])
    E=M(*[L(*z) for z in h["factor"][2]])
    T=[[lam*bar(A[k][l])+bar(B[k][l]) for l in range(4)] for k in range(4)]
    def unpack(v):
        assert len(v)==4
        return M(L(*v[:2]),L(*v[2:]))
    v=list(map(unpack,read("point16")))
    assert len(v)==4 and any(z!=0 for z in v)
    from plane16 import m,n
    assert v[0]*n==v[1]*m
    lin=[sum(x*y for x,y in zip(row,v)) for row in T]
    assert any(z!=0 for z in lin) and sum(x*y for x,y in zip(lin,v))==0
    print("plane, point and tangent checked")
    R=list(map(unpack,read("rank_two16")))
    assert len(R) == 10
    S = [[L(*a) for a in row] for row in read("pair9_16_0")[0]]
    for u in range(8):
        assert (
            sum(
                (1 if k == l else 2) * (R[x] * S[x][u] - lin[k] * lin[l] * bar(S[x][u]))
                for x, (k, l) in enumerate(IJ)
            )
            == 0
        )

    def r(k, l):
        return R[key(k, l)]

    a = r(0, 0)
    assert a != 0
    Y = [[r(0, k) * r(0, l) - a * r(k, l) for k in range(4)] for l in range(4)]

    # If the discriminant gives the right extension, Y=D Z Z^t.
    def divide(t, u):
        N = u.a * u.a - d * u.b * u.b
        assert N
        p = t * M(u.a, -u.b)
        return M(p.a / N, p.b / N)

    def root(t):
        n = (t.a * t.a - d * t.b * t.b).sqrt()
        for s in (n, -n):
            try:
                z = ((t.a + s) / 2).sqrt()
            except AssertionError:
                continue
            if z:
                b = M(z, t.b / (2 * z))
                assert b * b == t
                return b
        if not t.b:
            b = M(0, (t.a / d).sqrt())
            assert b * b == t
            return b
        raise AssertionError("no square root")

    w = root(divide(Y[1][1], E))
    Z = [divide(x, w * E) for x in Y[1]]
    assert Z[0] == 0 and Z[1] != 0
    assert Y == [[E * z * u for z in Z] for u in Z]
    print(i, j, "transferred tangent and rank-two factorization verified", flush=True)
    # Disjointness of the two factors, checked on the quartic over L.
    from flint import nmod_mat
    from sympy import primerange, sqrt_mod

    from quartic9 import mons

    def witness():
        for p in primerange(101, 3000):
            try:

                def mod(q, p=p):
                    return int(q.numerator) * pow(int(q.denominator), -1, p) % p

                for t in sqrt_mod(inp["D"], p, all_roots=True):

                    def val(u, t=t, p=p):
                        return (mod(u.a) + t * mod(u.b)) % p

                    for e in sqrt_mod(val(d), p, all_roots=True):

                        def spec(u, e=e, p=p):
                            return (val(u.a) + e * val(u.b)) % p

                        if pow(spec(E), (p - 1) // 2, p) != p - 1:
                            continue
                        rows = []
                        for l in (0, 1):
                            rows.append((1, [spec(r(l, k)) for k in range(4)]))
                        for H in (A, B):
                            rows.append(
                                (
                                    2,
                                    [
                                        val(H[l][k]) * (1 if l == k else 2)
                                        for l, k in IJ
                                    ],
                                )
                            )
                        out = []
                        for a0, co in rows:
                            for t0 in mons(3 - a0):
                                row = [0] * 20
                                for u, f0 in zip(mons(a0), co, strict=True):
                                    row[mons(3).index(tuple(sorted(u + t0)))] = f0 % p
                                out.append(row)
                        if nmod_mat(out, p).rank() == 20:
                            return p, t, e
            except ValueError:
                continue
        raise AssertionError("disjointness")

    print(i, j, "disjointness", witness(), flush=True)

    return M,L,d,E,R,Z,lin

if __name__=="__main__":
    if not __debug__:raise RuntimeError("enable assertions")
    verify()
