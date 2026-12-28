"""Recover the candidate section by logarithmic differentiation in a dual-number fibre."""

import json, time
from flint import fmpq_mat as Mat, nmod_mat
from trace16 import data, Q, dot

now = time.monotonic()


def log(*s):
    print("%.1f" % (time.monotonic() - now), *s, flush=True)


def solve(a, f, b, eps):
    if eps < 0:
        a = a.bar()
    K = type(a)

    def split(u):
        return K(u.a.a, u.b.a), K(u.a.b, u.b.b)

    H, I = split(a)
    F, J = split(f)
    D = 2 * H * F
    E = H * J - I * F
    values = [D * y + E * x for x, y in map(split, b)]
    mat = Mat(
        [
            x.coeffs()[:16] + x.coeffs()[32:48]
            for x in values + [K(0, 1) * x for x in values]
        ]
    )
    p = 1000000007
    red = nmod_mat(
        [
            [int(x.numerator) * pow(int(x.denominator), -1, p) % p for x in row]
            for row in mat.tolist()
        ],
        p,
    )
    log("sign", eps, "modular rank", red.rank())
    if red.rank() == 16:
        return
    inds = list(range(1, 8)) + list(range(9, 16))
    rows = mat.tolist()
    X = Mat([rows[i] for i in inds])
    # Pick independent equation rows.
    eq = []
    for j in range(32):
        if nmod_mat([[int(red[i, k]) for k in eq + [j]] for i in inds], p).rank() > len(
            eq
        ):
            eq.append(j)
    assert len(eq) == 14
    A = Mat([[X[i, j] for i in range(14)] for j in eq])
    Y = Mat([[-mat[0, j]] for j in eq])
    log("solving", len(str(A[0, 0])))
    v = A.solve(Y, algorithm="dixon")
    log("solution", len(str(v[0, 0])))
    assert X.transpose() * v == Mat([[-x] for x in rows[0]])
    coeff = [[Q(1), Q(0)]] + [[v[i, 0], v[i + 7, 0]] for i in range(7)]
    root = dot([K(x, y) for x, y in coeff], b)
    from trace16 import d
    h=f*root*root
    x,y=h.a.coeffs()[0],h.b.coeffs()[0]
    u,v=a.a.coeffs()[0],a.b.coeffs()[0]
    den=x*x-d*y*y
    pair=[(u*x-d*v*y)/den,(v*x-u*y)/den]
    assert a==K(*pair)*h
    out = dict(
        sign=eps, coeff=[list(map(str, c)) for c in coeff], beta=list(map(str, pair))
    )
    with open("trace_raw16.json", "w") as file:
        json.dump(out, file, indent=2)
        file.write("\n")
    log("beta", len(str(pair[0])))


if __name__ == "__main__":
    a, f, b, _, _ = data(0, True)
    log("got fibre")
    for sign in (1, -1):
        solve(a, f, b, sign)
