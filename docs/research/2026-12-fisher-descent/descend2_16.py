"""Explicit star descent over L for both scales of the eighth curve."""

from reduce_comp16 import L, M, read, unpack
from scalar2_16 import load
from trace16 import alpha


def multipliers():
    doc = read("scalar2_16")
    B = load("scalar2_16")
    beta = load("star2_16")
    h = unpack(doc["h"])
    assert B != 0 and beta * h.norm() == B
    scales = read("eighth_16")["options"]
    assert set(doc["solutions"]) == set(map(str, scales))
    for scale in scales:
        w = unpack(doc["solutions"][str(scale)])
        a = alpha(scale)
        assert w.norm() * L(a) == 2 * B
        mu = h / w
        assert 2 * beta * mu.norm() == L(a)
        yield scale, mu


def evaluate(x, S, bZ):
    """x is the constant coefficient of mu times the octic function."""
    return x + S / bZ


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    for scale, _ in multipliers():
        print(scale, "exact norm for the original star product verified")
