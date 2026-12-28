"""Test the tangent norm normalization at the four linear places over 442499."""

from lift11 import lifted, model, flatten, Q, read, fmpz
from local11 import basis
from wedge11 import comb


def multiplier(E):
    t = sum(read("star_12")["multiplier"], [])
    eta = comb(list(map(Q, t)) + [Q(0)] * 4, E)
    return eta * type(eta)(eta.a.bar())


def run():
    p = 442499
    assert fmpz(p).is_prime()
    m = fmpz(p) ** 12
    E = basis(12)
    D = (E[4] * E[4]).a
    R = read("rank11_12")
    a, b, c = [comb(list(map(Q, R[i])), E) for i in (0, 1, 4)]
    d = b * b - a * c
    k = multiplier(E)

    def strip(n):
        assert n
        v = 0
        while n % p == 0:
            v += 1
            n //= p
        return v, int(n % p)

    def leg(t):
        r = pow(t, (p - 1) // 2, p)
        assert r in (1, p - 1)
        return 1 if r == 1 else -1

    out = []
    for base in model(12, p, D):
        v = lifted(base, D, m)
        assert all((x - y) % p == 0 for x, y in zip(v, base))

        def local(z):
            x = flatten(z)
            den = fmpz(1)
            for t in x:
                den = den.lcm(t.denominator)
            num = sum((den * t).numerator * w for t, w in zip(x, v)) % m
            i, s = strip(num)
            j, t = strip(den)
            return i - j, leg(s * t)

        n, u = local(d)

        def symbol(z):
            i, t = local(z)
            return (-1) ** ((i * n * ((p - 1) // 2)) % 2) * u ** (i % 2) * t ** (n % 2)

        row = (
            base[1],
            base[2],
            base[4],
            local(a)[0],
            n,
            local(k)[0],
            symbol(a),
            symbol(k * a),
        )
        print(row, flush=True)
        out.append(row)
    assert len(out) == 4
    assert sorted(r[-2] for r in out) == [-1, -1, 1, 1]
    assert all(r[-1] == 1 for r in out)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    run()
