from checkl8 import *
from transfer64 import sub, mod, hnf


def run(h):
    Y = load(read(f"octic_plane_16_{100000+h}"))
    D = Z([(Y * g * Y.transpose()).entries() for g in source(16)])
    _, G = dual(R(Z(D.rref()[0].tolist()[:8])))
    assert G.rank() == 8 and Z(G.tolist() + D.tolist()).rank() == 8
    mats = [Z(24, 24, r) for r in G.tolist()]
    p = I(int(read(f"likely16_{h}")["p"], 16))
    A = next(g for g in mats if g.det() % (p**3))
    print("start", bits(A), flush=True)
    X = sub(A, p)
    assert X.nrows() == 1
    print("line", bits(X), flush=True)
    for g in mats:
        assert not any(mod(X * g, p).entries()) and not (X * g * X.transpose())[
            0, 0
        ] % (p * p)
    save(f"line16_{h}", rows(X))
    U = hnf(Z(X.tolist() + (eye(24) * p).tolist()))
    assert abs(U.det()) == p**23
    print("lll", flush=True)
    V = U.lll()
    print("lll done", bits(V), flush=True)
    B = Z([((V * g * V.transpose()) / (p * p)).entries() for g in mats])
    print("reduced", bits(B), flush=True)
    hh = gcd(*(abs(int(Z(24, 24, r).det())) for r in B.tolist()))
    print("remaining", hh, flush=True)
    save(f"smalloct16_{h}", dict(B=rows(B), V=rows(V)))


if __name__ == "__main__":
    run(int(sys.argv[1]))
