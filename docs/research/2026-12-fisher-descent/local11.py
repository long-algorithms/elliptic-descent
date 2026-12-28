"""Verify both everywhere soluble sections using exact rational and modular arithmetic."""

from trace11 import prep, read, flatten, R, Z, sys
from flint import fmpq as Q, nmod_mat as Mat, fmpz
from math import prod
from sympy import primerange, sqrt_mod


def matrix(rows):
    return R([[Q(t[0]) for t in r] for r in rows])


def eye(n):
    return Z([[int(j == k) for k in range(n)] for j in range(n)])


def integral(B):
    C, d = B.numer_denom()
    assert d == 1
    return C


def lattice(B):
    return Z([r for r in B.hnf().tolist() if any(r)])


def basis(i):
    F, u, N, _ = prep(i)
    return [N(u(r[:4]), u(r[4:])) for r in eye(8).tolist()]


def action(x, E):
    return R([flatten(v * x) for v in E])


def primeproof(O):
    assert O[0] == eye(8)
    trace = Z([[sum((A * B)[j, j] for j in range(8)) for B in O] for A in O])
    d = abs(trace.det())
    assert d
    factors = d.factor()
    assert prod(p**e for p, e in factors) == d
    for p, e in factors:
        assert fmpz(p).is_prime()
        p = int(p)
        if p == 2 or e < 2:
            continue

        def red(M):
            return Mat([[int(z % p) for z in r] for r in M.tolist()], p)

        frob = Mat([(red(M) ** (p**3)).tolist()[0] for M in O], p)
        ker, k = frob.transpose().nullspace()
        if k == 0:
            continue
        J = lattice(
            Z(
                [[int(ker[j, h]) for j in range(8)] for h in range(k)]
                + (p * eye(8)).tolist()
            )
        )
        V = R(J).inv()
        acts = Z([integral(R(J * A) * V).entries() for A in O])
        assert red(acts).rank() == 8
    print("maximal at odd primes", d.bit_length())


def fields(E):
    k = (E[1] * E[1]).a.a.a
    # A square has square norm, hence square residue at every good degree-one prime.
    for t in [(E[2] * E[2]).a.a, (E[4] * E[4]).a.norm()]:
        for p in primerange(3, 1000):
            if not (k.numerator * t.a.denominator * t.b.denominator) % p:
                continue

            def red(a):
                return int(a.numerator) * pow(int(a.denominator), -1, p) % p

            if any(
                pow((red(t.a) + r * red(t.b)) % p, (p - 1) // 2, p) == p - 1
                for r in sqrt_mod(red(k), p, all_roots=True)
            ):
                break
        else:
            raise ArithmeticError("missing nonsquare witness")
        print("tower nonsquare", p)


def stable(i, W, L, E):
    fields(E)
    D = matrix(read(f"ob11_{i}"))
    B = [
        action(sum(v * z for z, v in zip(row, E, strict=True)), E) for row in D.tolist()
    ]
    O = [integral(D * T * D.inv()) for T in B]
    primeproof(O)
    V = W.transpose() * (W * W.transpose()).inv()
    for T in B:
        Y = R(
            [
                sum([(R([row[h : h + 8]]) * T).entries() for h in range(0, 32, 8)], [])
                for row in W.tolist()
            ]
        )
        U = integral(Y * V)
        assert R(U) * W == Y
        integral(L * T.transpose() * L.inv())


def real(i, L, G, E):
    if i == 12:
        assert (E[1] * E[1]) == -42697082055
        return

    def sign(t, s):
        if not s:
            return int(t > 0) - int(t < 0)
        a = sign(t.a, s[:-1])
        b = s[-1] * sign(t.b, s[:-1])
        if a * b >= 0:
            return a or b
        return a * sign(t.a * t.a - t.b * t.b * squares[len(s) - 1], s[:-1])

    squares = [(E[1] * E[1]).a.a.a, (E[2] * E[2]).a.a, (E[4] * E[4]).a]
    signs = [()]
    for v in squares:
        signs = [s + (b,) for s in signs if sign(v, s) == 1 for b in (1, -1)]
    assert len(signs) == 4
    D = L.inv() * R([[A[j, k] for j in range(3) for k in range(3)] for A in G])
    q = [sum(x * y for y, x in zip(r, E)) for r in D.transpose().tolist()]
    a, b, c, _, d, e, _, _, f = q
    det = a * (d * f - e * e) + b * (c * e - b * f) + c * (b * e - c * d)
    piv = [a, a * (a * d - b * b), (a * d - b * b) * det]
    for s in signs:
        assert {sign(x, s) for x in piv} == {1, -1}
    print("four indefinite real restrictions")


def verify(i):
    a = read(f"trace11_{i}")
    b = read(f"bal11_{i}")
    c = read(f"plane11_{i}")
    X = matrix(c["X"])
    T = matrix(c["L"])
    L = T * matrix(a["change"])
    W = X * matrix(b["X"])
    assert W.rank() == W.nrows() == 24 and W.ncols() == 32 and L.det() != 0
    A = [Z(32, 32, list(map(int, r))) for r in b["forms"]]
    C = integral(T * R([(X * R(B) * X.transpose()).entries() for B in A]))
    G = [Z(24, 24, r) for r in C.tolist()]
    assert all(x == x.transpose() for x in G)
    E = basis(i)
    stable(i, W, L, E)
    assert (
        abs(lattice(Z([r for g in G for r in g.tolist()])).det())
        == {12: 16, 16: 256}[i]
    )
    real(i, L, G, E)
    v = Z([read(f"hens11_{i}")])
    J = Z([(2 * v * g).entries() for g in G])
    H = lattice(J.transpose())
    assert H.nrows() == 8
    d = int(R(H).inv().numer_denom()[1])
    h = (d & -d).bit_length() - 1
    assert all((v * g * v.transpose())[0, 0] % (2 ** (2 * h + 1)) == 0 for g in G)
    print("simultaneous Hensel witness", i, 2 * h + 1, h)
    return W, L, G


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError
    verify(int(sys.argv[1]))
