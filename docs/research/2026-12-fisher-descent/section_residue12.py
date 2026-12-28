"""Check the remaining residue directly in tower coordinates after section12."""

from math import prod
from check_reduce2 import d, q, delta, K, L, M, inputs, verify
from section12 import P, T, section, norm, diagonal, support


def check_prime(B, H, n):
    x = prod(diagonal(H))

    def reduce(z):
        if type(z) == M:
            return (reduce(z.a) + e * reduce(z.b)) % n
        if type(z) == L:
            return (reduce(z.a) + s * reduce(z.b)) % n
        if type(z) == K:
            return (reduce(z.a) + r * reduce(z.b)) % n
        return int(z.numerator) * pow(int(z.denominator), -1, n) % n

    def root(z):
        return -reduce(z.a) * pow(reduce(z.b), -1, n) % n

    r = root(x.norm().norm())
    s = root(x.norm())
    e = root(x)
    assert (
        (r * r - d) % n == (s * s - reduce(q)) % n == (e * e - reduce(delta)) % n == 0
    )
    assert r * s * e % n and reduce(x) == 0
    rows = [[1, 0, 0, 0], [0, 1, 0, 0], [0, 0, P, reduce(T)]]

    def pair(v, w):
        return (
            sum(v[i] * w[j] * reduce(B[i][j]) for i in range(4) for j in range(4)) % n
        )

    G = [[pair(v, w) for w in rows] for v in rows]
    assert G == [[reduce(z) for z in row] for row in H]
    a, b, c = G[0][0], G[0][1], G[1][1]
    disc = (b * b - a * c) % n
    assert a and pow(disc, (n - 1) // 2, n) == 1
    return reduce, G


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    _, B = verify(*inputs())
    H = section(B)
    n = abs(int(norm(prod(diagonal(H)))))
    for l in support(B):
        while n % l == 0:
            n //= l
    assert n.bit_length() == 1825
    check_prime(B, H, n)
    print("Smooth binary zero at the remaining degree-one place")
