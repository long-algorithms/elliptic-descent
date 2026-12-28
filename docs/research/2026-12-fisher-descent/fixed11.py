"""Factor the determinant and construct the fixed parameter for the next tangent."""

from compact11 import compact
from quartic11 import quadratic, extend, read, Q, pack, bits, arguments, save
from quartic9 import key
from third_pencil import coefficients, det


def setup(i, j):
    if j == 0:
        doc = read(f"dlfour{i}_1")
        L = quadratic(doc["D"])
        k = L(*[Q(*z) for z in doc["d"]])
        M = extend(L, k)

        def unpack(z):
            return M(L(*z[:2]), L(*z[2:]))

        D = unpack(sum(read(f"pencil9_{i}")["0"]["factor"][2], []))
    else:
        if i == 12:
            from check_reduce2 import M, unpack
            from check_transfer12 import factor
        else:
            from reduce_comp16 import M, unpack
            from check_comp_transfer16 import factor
        D = factor()
    return M, unpack, D


def resolve(i, j, reduced=True):
    tag = "small_" if reduced else ""
    name = "basis11" if reduced else "quartic11"
    F, unpack, old = setup(i, j)
    doc = read(f"{name}_{i}_{j}")
    M = compact(F, F(0))

    def load(z):
        return M(unpack(z))

    def mx(v):
        t = list(map(load, v))
        return [
            [t[key(x, y)] * (1 if x == y else Q(1, 2)) for x in range(4)]
            for y in range(4)
        ]

    def raw(z):
        return unpack(z.coords())

    H, J = map(mx, doc["pencil"])
    a = det(H)
    b, c, d, e = coefficients(H, J)
    E = read(f"lfour{i}_1")[0]
    A, B = E["A"], E["B"]
    c4, c6 = 16 * (A * A - 3 * B), -64 * A**3 + 288 * A * B
    I = 12 * e - 3 * b * d + c * c
    L = 72 * c * e + 9 * b * c * d - 27 * d * d - 27 * b * b * e - 2 * c * c * c
    t = L * c4 / (2 * c6 * I)
    assert t != 0 and t * t * c4 == I and 2 * c6 * t * t * t == L
    print("invariants verified", bits([[raw(t)]]), flush=True)
    r = b / 2
    s = (c - 4 * A * t) / 6
    D = r * r + 2 * s - c
    h = (r * s - d / 2) / D
    assert D != 0 and s * s - D * h * h == e
    assert r * r + 2 * s - D == c and 2 * (r * s - D * h) == d
    v = h * h - r * h + s
    print("quartic factors", bits([[raw(D), raw(v)]]), flush=True)

    scale = raw(t * a).sqrt()
    assert M(scale) * M(scale) == t * a
    save(
        f"{tag}fac11_{i}_{j}",
        pack([[raw(z) for z in [a, b, c, d, e, t, r, s, D, h, v]]]),
    )
    return F, unpack, old, M, H, J


def fixed(i, j, reduced=True):
    tag = "small_" if reduced else ""
    F, unpack, old, M, H, J = resolve(i, j, reduced)
    a, b, c, d, e, t, r, s, D, h, v = map(unpack, read(f"{tag}fac11_{i}_{j}")[0])
    u = (D / old).sqrt()
    g = (v.bar() / old).sqrt()
    assert u * u * old == D and g * g * old == v.bar() and g != 0
    print("scales", bits([[u, g]]), flush=True)
    N = extend(F, old)
    S = extend(M, M(old))

    def slow(x):
        return N(unpack(x.a.coords()), unpack(x.b.coords()))

    def fast(x):
        return S(M(x.a), M(x.b))

    B = S(M(r), M(u))
    C = S(M(s), M(u * h))
    disc = B * B - 4 * C
    for sign in [1, -1]:
        x = S(-M(h.bar()), M(g) * sign)
        z = x * x + x * M(r.bar()) + M(s.bar())
        det0 = (z * z - (x + M(h.bar())) * (x + M(h.bar())) * M(D.bar())) * M(a.bar())
        ratio = slow(det0 / disc)
        print("ratio", sign, bits([[ratio]]), flush=True)
        try:
            root = ratio.sqrt()
        except AssertionError:
            continue
        assert root != 0 and fast(root) * fast(root) * disc == det0

        def conj(z):
            return M(unpack(z.coords()).bar())

        Q0 = [
            [x * conj(w) + S(conj(y)) for w, y in zip(row, col, strict=True)]
            for row, col in zip(H, J, strict=True)
        ]
        assert det(Q0) == det0
        print("match", sign, bits([[root]]), flush=True)
        save(f"{tag}fx11_{i}_{j}", pack([[u, g * sign, root.a, root.b]]))
        return
    raise ValueError


if __name__ == "__main__":
    fixed(*arguments())
