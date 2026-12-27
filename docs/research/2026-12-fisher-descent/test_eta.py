"""Compare the rational Hilbert reduction with local symbols over the quadratic field."""

from math import prod

from cypari import pari

from eta_lift import INPUT, delta, input_data, symbol


def run():
    pari.allocatemem(160000000, silent=True)
    for i in INPUT:
        _, _, S, d, _, _, _ = input_data(i)
        r = pari(f"Mod(x,x^2-{d})")
        nf = pari.nfinit(r.mod())
        a, b = delta(i)
        z = a + b * r
        count = 0
        for p in S[1:]:
            places = list(pari.idealprimedec(nf, p))
            for x, y in [
                (1, 0),
                (-1, 0),
                (p, 0),
                (0, 1),
                (a, b),
                (-a, -b),
                (a + p, b),
                (53 * int(p), -37),
                (p - 1, 1),
                (3, 5),
            ]:
                assert symbol(i, x, y, p) == prod(
                    int(pari.nfhilbert(nf, x + y * r, z, q)) for q in places
                ), (i, p, x, y)
                count += 1
        print(i, count, "local symbols checked", flush=True)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    run()
