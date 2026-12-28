from fieldaction import forms, read, I, Z
from shrink11 import profile
from math import prod
import sys


def verify(i):
    F = forms(i)
    d = read(f"balanced_system{i}")
    assert len(d["forms"]) == len(F) == 16
    assert all([I(x) for x in r] == g.entries() for r, g in zip(d["forms"], F))
    S = profile(F)
    print(
        "polar rank",
        len(S),
        "order",
        prod(S).bit_length(),
        "elementary",
        [(n, S.count(n)) for n in sorted(set(S))],
        flush=True,
    )
    assert len(S) == 64
    if i == 16:
        P = 2 * (11 * 17 * 23 * 59 * 61 * 89 * 2069 * 5981) ** 4
    else:
        a = next(int(m) for m, k in read("largerows12") if k == 16)
        P = 2**9 * 13**2 * (19 * 29 * 43 * 89 * 203659) ** 4 * 251**2 * a**16
    assert prod(S) == P
    T = [
        Z(
            [
                [(g[j, k] // (1 + (j == k))) for j in range(64) for k in range(j, 64)]
                for g in F
            ]
        ).transpose()
    ]
    assert prod(profile(T)) == 1
    print("primitive value lattice", flush=True)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError
    verify(int(sys.argv[1]))
