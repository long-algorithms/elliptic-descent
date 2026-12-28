"""Reduce the half system and the pencil by saturating their rational spans."""

from fixed11 import setup, compact
from quartic11 import elimination, IJ, lin, pack, bits, read, arguments, save
from flint import fmpz_mat as Z, fmpq_mat as R, fmpq as Rscalar
from time import monotonic


def dual(T):
    X, d = T.numer_denom()
    t = monotonic()
    print("start", T.nrows(), T.ncols(), d.bit_length(), flush=True)
    A = X.transpose().hnf()
    h = Z([r for r in A.tolist() if any(r)])
    print("hnf", max(x.bit_length() for x in h.entries()), monotonic() - t, flush=True)
    # H is upper triangular. Avoid a large dense rational inversion.
    n = h.ncols()
    assert h.nrows() == n and all(h[i, j] == 0 for i in range(n) for j in range(i))
    U = R(n, n)
    for i in range(n - 1, -1, -1):
        for j in range(i, -1, -1):
            U[i, j] = (
                d * int(i == j) - sum(h[j, k] * U[i, k] for k in range(j + 1, i + 1))
            ) / Rscalar(h[j, j])
    print("dual", monotonic() - t, flush=True)
    W = U * T
    G, d = W.numer_denom()
    assert d == 1
    print(
        "preLLL", max(x.bit_length() for x in G.entries()), monotonic() - t, flush=True
    )
    g, m = G.lll(transform=True)
    print(
        "postLLL", max(x.bit_length() for x in g.entries()), monotonic() - t, flush=True
    )
    assert abs(m.det()) == 1
    return R(m) * U, g


def select(rows, n):
    out = []
    for r in rows:
        if not elimination(out + [r])[0]:
            out.append(r)
            if len(out) == n:
                return out
    raise ValueError


def invert(T):
    ker, solve = elimination(T)
    assert not ker
    F = type(T[0][0])
    return [solve([F(int(i == j)) for j in range(len(T))]) for i in range(len(T))]


def transform(Q, P):
    def prod(i, j, k, l):
        return P[i][k] * P[j][l] + (P[i][l] * P[j][k] if k != l else 0)

    return [sum(x * prod(i, j, k, l) for x, (i, j) in zip(Q, IJ)) for k, l in IJ]


def shorten(i, j):
    M, unpack, old = setup(i, j)
    doc = read(f"quartic11_{i}_{j}")
    field = compact(M, M(1))
    n = 4 if j == 0 else 8
    v = [field(unpack([int(h == k) for k in range(n)])) for h in range(n)]

    def row(r):
        return [field(unpack(z)) for z in r]

    def reduced(B):
        T = R([[x for z in r for x in (z * c).coords()] for r in B for c in v])
        L, G = dual(T)

        def decode(r):
            return row([r[h : h + n] for h in range(0, len(r), n)])

        U = select([decode(r) for r in L.tolist()], len(B))
        V = [lin(r, B) for r in U]
        assert all(x.denominator == 1 for r in V for z in r for x in z.coords())
        print("reduced", bits(V), flush=True)
        return U, V

    W, B = reduced([row(r[:8]) for r in doc["sections"]])
    Y = invert(W)
    print("change", bits(W), bits(Y), flush=True)
    orig = [row(r) for r in doc["pencil"]]
    P = [transform(r, Y) for r in orig]
    print("transform", bits(P), flush=True)
    S, Q = reduced(P)
    for a, b in zip(S, Q, strict=True):
        assert transform(b, W) == lin(a, orig)
    save(f"basis11_{i}_{j}", dict(basis=pack(B), pencil=pack(Q)))
    save(f"short11_{i}_{j}", dict(W=pack(W), S=pack(S), pencil=pack(Q), basis=pack(B)))


if __name__ == "__main__":
    shorten(*arguments())
