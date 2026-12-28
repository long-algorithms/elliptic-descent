"""Check the serialized projective multiplier and integer table, without LLL."""

from itertools import combinations_with_replacement
from third_pencil import setup, read


def check(i):
    K, L, M, H, J, D, d, q = setup(i)

    def lv(v):
        return L(*[K(*pair) for pair in v])

    obj = read(f"short_comp_{i}")
    table = [[int(x) for x in row] for row in obj["quad"]]
    a = M(*map(lv, obj["mul"]))
    assert a != 0
    fixed = read(f"fixed2_{i}")["fixed"]
    y, g = map(lv, fixed)
    for (h, j), row in zip(
        combinations_with_replacement(range(4), 2), table, strict=True
    ):
        assert len(row) == 8
        m = M(*[L(K(*row[u : u + 2]), K(*row[u + 2 : u + 4])) for u in (0, 4)])
        assert m == a * M(y * H[h][j].bar() + J[h][j].bar(), g * H[h][j].bar())
    print(
        i,
        "verified ten entries, largest bit length",
        max(z.bit_length() for row in table for z in row),
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    for i in (12, 16):
        check(i)
