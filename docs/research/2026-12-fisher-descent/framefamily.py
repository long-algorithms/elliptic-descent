from checkl8 import *


def frame(i, t, x, j):
    nf, A, U, B = field(i)
    s = read(f"last_{i}_{t}_{x}_{j}")
    F, S, L = map(load, [s[k] for k in ("F", "S", "L")])
    H = L * load(read(f"wedge_map_{i}")["X"])
    v = H
    vv = []
    for _ in range(8):
        vv += v.tolist()
        v = v * A.transpose()
    print("degree", Z(vv).rank(), flush=True)
    E = Z([(H * g * H.transpose()).entries() for g in source(i)])
    P = load(read(f"quartic_plane_{i}")["C"])
    C = Z(P.tolist() + (P * U[1]).tolist())
    assert C.rank() == 8 and Z((C * E).tolist() + [F.entries()]).rank() == 1
    k = next(k for k, a in enumerate(F.entries()) if abs(a) == 1)
    J = E - Z(16, 1, E.transpose().tolist()[k]) * Z([F.entries()]) * F.entries()[k]
    assert not any((C * J).entries()) and J.rank() == 8
    y = Z([next(r for r in J.transpose().tolist() if any(r))])
    V = B * R([(y * u.transpose()).entries() for u in U])
    idx = next(
        c
        for c in combinations(range(16), 8)
        if R([V.transpose().tolist()[k] for k in c]).det()
    )
    D, q = (
        R([J.tolist()[k] for k in idx]).transpose()
        * R([V.transpose().tolist()[k] for k in idx]).transpose().inv()
    ).numer_denom()
    assert R(D) * V == q * R(J.transpose())
    print("frame", bits(D), q.bit_length(), flush=True)
    M = mat(D.transpose())
    I0 = gp.idealhnf(nf, 0)
    for z in M:
        if any(z):
            I0 = gp.idealadd(nf, I0, z)
    I1 = gp.idealinv(nf, I0)
    dd = gp.denominator(I1)
    J1 = Z((dd * I1).python()).transpose().lll()
    scale = gp.Col(list(map(int, J1.tolist()[0]))) / dd
    vals = [gp.nfeltmul(nf, scale, z) for z in M]
    assert all(gp.denominator(z) == 1 for z in vals)
    E1 = Z([list(map(int, gp.nfalgtobasis(nf, z))) for z in vals])
    print("small", bits(E1), gp.idealnorm(nf, gp.idealmul(nf, I0, scale)), flush=True)
    save(f"fam_{i}_{t}_{x}_{j}", dict(D=rows(E1), S=rows(S), F=rows(F)))
    return E1, S, F, nf


if __name__ == "__main__":
    frame(*map(int, sys.argv[1:]))
