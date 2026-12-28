"""An exact totally isotropic space for one transferred coefficient over K."""

from check_reduce2 import d, K, L, M, verify, inputs, read, congruence


def parse(data):
    return [
        [M(*[L(*[K(*v) for v in pair]) for pair in x]) for x in row] for row in data
    ]


def rank(A):
    A = [list(row) for row in A]
    piv = 0
    for j in range(len(A[0])):
        i = next((i for i in range(piv, len(A)) if A[i][j] != 0), None)
        if i is None:
            continue
        A[i], A[piv] = A[piv], A[i]
        u = A[piv]
        for i in range(piv + 1, len(A)):
            if A[i][j] != 0:
                c = A[i][j] / u[j]
                A[i] = [x - c * y for x, y in zip(A[i], u)]
        piv += 1
    return piv


def sign(x, r):
    a, b = x.a, x.b * r
    assert x != 0
    if a * b >= 0:
        return 1 if a + b > 0 else -1
    return (1 if a > 0 else -1) * (1 if a * a > d * b * b else -1)


def signature(A, r):
    signs = []
    while A:
        z = A[0][0]
        signs.append(sign(z, r))
        A = [
            [a - A[i][0] * A[0][j] / z for j, a in enumerate(row) if j]
            for i, row in enumerate(A)
            if i
        ]
    return signs.count(1), signs.count(-1)


def check(B, data):
    S = parse(data)
    assert len(S) == 5 and all(len(row) == 4 for row in S)
    # Coefficients of 1,e over L. Independent over L implies independent over K.
    assert rank([[v for x in row for v in (x.a, x.b)] for row in S]) == 5
    G = congruence(B, S)
    assert all(z.b.a == 0 for row in G for z in row)
    D = [[z.b.b for z in row] for row in G]
    assert rank(D) == 5
    assert [signature(D, r) for r in [1, -1]] == [(3, 2), (4, 1)]
    return S, D


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    _, B = verify(*inputs())
    S, D = check(B, read("plane2_12"))
    print(
        "Five independent directions, first coefficient zero, second nonsingular with signatures (3,2) and (4,1)"
    )
