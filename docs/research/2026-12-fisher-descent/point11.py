from wedge11 import *
from short11 import dual


def lift(i):
    E = basis(i)
    W, L, F = verify(i)
    X = matrix(read(f"zero11_{i}"))
    T = matrix(read(f"wedge11_{i}")["T"])
    h = (X * T).entries()
    a = [comb(h[k : k + 8], E) for k in range(0, 24, 8)]

    def coords(row):
        return [comb(row[k : k + 8], E) for k in range(0, 32, 8)]

    V = list(map(coords, W.tolist()[:3]))
    P = [sum(u * v for u, v in zip(a, col)) for col in zip(*V)]
    print(
        "initial",
        max(t.numerator.bit_length() for z in P for t in flatten(z)),
        flush=True,
    )
    C = R([[t for z in P for t in flatten(z * c)] for c in E])
    U, G = dual(C)
    y = comb(U.tolist()[0], E)
    v = [z * y for z in P]
    assert [t for z in v for t in flatten(z)] == G.tolist()[0]
    save(f"point11_{i}", pack([v]))
    validate(i)


def validate(i):
    E = basis(i)
    v = [comb(list(map(Q, z)), E) for z in read(f"point11_{i}")[0]]
    A = [[comb(flatten(z), E) for z in row] for row in prep(i)[3]]
    w = [sum(x * y for x, y in zip(v, r, strict=True)) for r in A]
    assert any(z != 0 for z in v) and any(z != 0 for z in w)
    assert sum(x * y for x, y in zip(v, w, strict=True)) == 0
    print("isotropic vector verified", i, flush=True)
    return v, w


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError
    lift(int(sys.argv[1]))
