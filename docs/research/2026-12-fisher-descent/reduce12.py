"""Build the local and global variable-lattice changes for the compact Fisher 12 pencil."""

from block_reduce11 import (
    I,
    Z,
    load,
    read,
    save,
    rows,
    compress,
    mod,
    data,
    spl,
    setup,
    null,
    hnf,
    coprime,
)
from crtblock11 import combine, lower
from primeblock11 import eye, local
from sympy import primerange
from math import prod
from time import monotonic
import argparse


def analyze():
    D = I(read("det12")[0])
    assert D.bit_length() == 414632
    small = []
    print("det", D.bit_length(), flush=True)
    for p in primerange(2, 200000):
        if D % p:
            continue
        small.append(p)
        k = 0
        while not D % p:
            D //= p
            k += 1
        print("small", p, k, flush=True)
    print("stripped", D.bit_length(), flush=True)
    _, u, _ = setup(12, 2)
    B = [D]
    for i, f in enumerate(read("small_fac11_12_2")[0]):
        q = u(f).norm().norm()
        N = q.a * q.a - 828680528299 * q.b * q.b
        for j, y in enumerate((N.numerator, N.denominator)):
            z = spl(D, y)
            if z != 1:
                B.append(z)
                print("part", i, j, z.bit_length(), flush=True)
    A = coprime(list(map(int, B)))
    print("support", [p.bit_length() for p in A], flush=True)
    save("supp12", [str(I(x)) for x in A])
    return small


def split_support(W):
    z = I(read("supp12")[-1])
    m = z.root(3)
    assert m**3 == z
    t = monotonic()

    def check(m):
        print("test", m.bit_length(), monotonic() - t, flush=True)
        try:
            V = null(W, m)
            print("free", m.bit_length(), V.nrows(), monotonic() - t, flush=True)
            save(f"ufree{m.bit_length()}", [str(m), rows(V)])
        except ValueError as e:
            kind, d = e.args[0]
            assert kind == "split"
            a = spl(m, d)
            print(
                "split",
                d.bit_length(),
                a.bit_length(),
                (m // a).bit_length(),
                monotonic() - t,
                flush=True,
            )
            save(f"split{m.bit_length()}", list(map(str, [m, d, a])))
            if a != m:
                for r in [a, m // a]:
                    while r.is_square():
                        r = r.sqrt()
                    check(r)

    check(m)


def step(W, F, m, T=None):
    try:
        V = null(W, m) if T is None else T
        k = V.nrows()
        if not k:
            return []
        assert not any(mod(W * V.transpose(), m).entries())
        C = Z([r for a in F for r in (V * a * V.transpose()).tolist()])
        assert not any(mod(C, m).entries())
        U = null(C / m, m)
        print("kernel", m.bit_length(), k, U.nrows(), flush=True)
        if not U.nrows():
            return []
        B = mod(U * V, m)
        p = [max(j for j, x in enumerate(r) if x) for r in B.tolist()]
        if all(B[t, j] == int(t == a) for a, j in enumerate(p) for t in range(len(p))):
            Z0 = dict(zip(p, B.tolist()))
            H = Z([Z0.get(i, [m * (j == i) for j in range(64)]) for i in range(64)])
        else:
            print("hnf", m.bit_length(), flush=True)
            H = lower(Z(B.tolist() + (eye(64) * m).tolist()))
        assert prod(H[i, i] for i in range(64)) == m ** (64 - B.nrows())
        return [[str(m), rows(H)]]
    except ValueError as e:
        kind, g = e.args[0]
        assert kind == "split"
        x = spl(m, g)
        print("split", m.bit_length(), g.bit_length(), x.bit_length(), flush=True)
        if x == m and m.is_square():
            return step(W, F, m.sqrt())
        assert x != m
        return step(W, F, x) + step(W, F, m // x)


def large(W, F):
    D = I(read("det12")[0])
    for p in primerange(2, 200000):
        while not D % p:
            D //= p
    z = [I(v) for v in read("supp12")]
    a = z[0].root(3)
    assert a**3 == z[0]
    out = []
    for m in [a] + z[1:4]:
        out += step(W, F, m)
    v = []
    for size in [1506, 7924]:
        m, U = read(f"ufree{size}")
        v.append(I(m))
        out += step(W, F, I(m), load(U))
    assert (v[0] * v[1] ** 4) ** 3 == z[4]
    assert prod(m**k for m, k in zip([a] + z[1:4] + v, [24, 16, 4, 8, 12, 48])) == D
    save("blocks12big", out)


def smallprime(F, support):
    out = []
    for p in support:
        K, n = local(F, I(p))
        if n > 1:
            out.append([str(n), rows(K)])
    save("checkedprimes12", out)


def run(resume):
    if resume:
        W = load(read("wblock12"))
        assert abs(W.det()) == I(read("det12")[0])
    else:
        W = compress(12)
        save("det12", [str(abs(W.det()))])
    support = analyze()
    F = data(12)
    smallprime(F, support)
    split_support(W)
    large(W, F)
    A = [(I(m), load(r)) for m, r in read("blocks12big")]
    A += [(I(m), lower(load(r))) for m, r in read("checkedprimes12")]
    combine(A, "checkedjoin12", center=True)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--resume",
        action="store_true",
        help="reuse the compressed row basis and determinant",
    )
    run(parser.parse_args().resume)
