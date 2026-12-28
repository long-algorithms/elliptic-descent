"""Retest the three large moduli after their first enlargement."""

from block_reduce11 import load, read, data, modulus, mod, Z, null

if not __debug__:
    raise RuntimeError
W = load(read("wblock16"))
F = data(16)
assert null(W, modulus(0)).nrows() == 20
for j in [4, 5, 2]:
    m = modulus(j)
    V = load(read(f"rad16_{j}"))
    piv = {max(t for t, x in enumerate(r) if x): r for r in V.tolist()}
    X = Z([piv.get(i, [m * (t == i) for t in range(64)]) for i in range(64)])
    A = null((W * X.transpose()) / m, m)
    print("first", j, A.nrows(), flush=True)
    assert A.nrows() == {4: 6, 5: 24, 2: 0}[j]
    if not A.nrows():
        continue
    Y = A * X
    Z0 = Z([r for G in F for r in (V * G * Y.transpose()).tolist()])
    assert not any(mod(Z0, m * m).entries())
    B = null(Z0 / (m * m), m)
    print("second", j, B.nrows(), flush=True)
    assert B.nrows() == A.nrows()
    if B.nrows():
        Q = mod(B * A, m) * X
        Z0 = Z([r for G in F for r in (Q * G * Q.transpose()).tolist()])
        assert not any(mod(Z0, m**3).entries())
        C = null(Z0 / (m**3), m)
        print("third", j, C.nrows(), flush=True)
        assert C.nrows() == 0
