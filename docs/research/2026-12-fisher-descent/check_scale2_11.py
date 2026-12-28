"""Check that the supplied constants are nonsquares even in the next quadratic extension."""

from aligned11 import read, import_module, tau, flatten
from audit11 import bases
from flint import fmpz
import sys


def check(i):
    F = import_module("check_reduce2" if i == 12 else "reduce_comp16")
    k, h, t = map(F.unpack, read(f"align11_{i}")[0])
    assert tau(t, i) == t and k * t * t == h != 0
    if i == 12:
        tag = ""
        p, r, u, e = 151, 142, 144, 99
        expected = (131, 61, 69, 97)
    else:
        assert i == 16
        tag = "small_"
        p, r, u, e = 179, 128, 77, 144
        expected = (150, 33, 133, 19)
    D = F.unpack(read(f"{tag}fac11_{i}_2")[0][8])
    assert fmpz(p).is_prime() and r * u * e % p
    v = next(z for z in bases(i, 2, p) if (z[1], z[2], z[4]) == (r, u, e))

    def red(z):
        return (
            sum(
                int(x.numerator % p) * pow(int(x.denominator % p), -1, p) * y
                for x, y in zip(flatten(z), v, strict=True)
            )
            % p
        )

    a, b, c, d = map(red, (k, h, t, D))
    assert (a, b, c, d) == expected and a * c * c % p == b
    assert pow(d, (p - 1) // 2, p) == 1
    assert pow(a, (p - 1) // 2, p) == pow(b, (p - 1) // 2, p) == p - 1
    print("nonsquare at a split place", i, p, expected)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError
    check(int(sys.argv[1]))
