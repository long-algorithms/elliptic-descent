"""Model two. Align the blocks and compute the multiplier of the next binary form."""

from quartic11 import read, bits, save, pack
from importlib import import_module
import sys


def tau(x, i):
    assert i in (12, 16)
    return type(x)(x.a.bar(), x.b.bar() if i == 12 else -x.b.bar())


def multipliers(i):
    field = import_module("check_reduce2" if i == 12 else "reduce_comp16")
    descent = import_module(f"descend2_{i}")
    trace = import_module(f"trace{i}")
    K, L, M = field.K, field.L, field.M
    out = []
    for scale, mu in descent.multipliers():
        alpha = trace.alpha(scale)
        beta = K(*read(f"bar2_{i}")[str(scale)]["beta"])
        lam = L(*[K(*z) for z in read(f"lastnorm{i}")[str(scale)]["lam"]])
        assert lam.norm() * alpha == beta != 0
        rho = M(lam) * mu * alpha
        k = M(L(beta)) * alpha * mu * tau(mu, i)
        assert k == tau(k, i) and k == rho * tau(rho, i) != 0
        print("scale", scale, "kappa", bits([[k]]), flush=True)
        out.append((scale, mu, k))
    return out


def compare(i):
    data = multipliers(i)
    k, h = [v[2] for v in data]
    t = (h / k).sqrt()
    assert tau(t, i) == t and t * t * k == h != 0
    print("scale ratio square", bits([[t]]), flush=True)
    save(f"align11_{i}", pack([[k, h, t]]))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError
    compare(int(sys.argv[1]))
