"""Verify a ternary restriction, after the compressed-matrix checks."""

from section_field16 import *
from flint import fmpz_mod_poly_ctx


def prime_data(H, n):
    assert p.ispseudoprime(n)
    P = nf[0]
    Rn = fmpz_mod_poly_ctx(n)

    def mod(x):
        return int(x.numerator()) * pow(int(x.denominator()), -1, n) % n

    def pol(x):
        return Rn([mod(x.polcoef(i)) for i in range(9)])

    w = pol(P).gcd(pol(emb(det3(H)).lift()))
    assert w.degree() == 1
    r = (-int(w[0]) * pow(int(w[1]), -1, n)) % n

    def red(x):
        return int(pol(emb(x).lift())(r))

    A = [[red(x) for x in row] for row in H]
    u = A[0][1] ** 2 - A[0][0] * A[1][1]
    assert A[0][0] and pow(u, (n - 1) // 2, n) == 1
    return red, A


def check():
    t, n = read("chosen_b16")
    n = int(n)
    H = section(t)
    assert det3(H) != 0 and emb(det3(H)) == f(t)
    assert p.isprime(n)
    u = p.norm(f(t)) / I3
    assert p.denominator(u) == 1
    u = int(u)
    count = 0
    for h in primes:
        assert p.isprime(h)
        while not u % h:
            u //= h
        for P in p.idealprimedec(nf, h):
            assert test(t, P)
            count += 1
    assert u == n
    prime_data(H, n)
    print("verified section", t, count, n.bit_length())


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    check()
