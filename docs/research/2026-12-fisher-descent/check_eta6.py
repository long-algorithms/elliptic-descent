"""Independent replay for both second 8-coverings. Uses no PARI or generator."""

from fractions import Fraction
from itertools import combinations, combinations_with_replacement
from math import prod, lcm
from pathlib import Path
import json
from sympy import sqrt_mod
from check_eta4 import verify, INPUT
from check_four import local_classes, square, hilbert, v
from check_five import geometric, reconstruct
from check_local import local


def direct_point(o, even, odd, p, x, w, k):
    # Independent test in integers. Fix two of the four projective coordinates.
    assert (
        len(x) == 4 and all(type(t) is int for t in x + [w]) and any(t % p for t in x)
    )

    def form(c, x, n):
        return sum(
            a * prod(m)
            for a, m in zip(c, combinations_with_replacement(x, n), strict=True)
        )

    def grad(c):
        q = form(c, x, 2)
        return [
            form(c, [t + int(i == j) for j, t in enumerate(x)], 2) - q - c[h]
            for i, h in enumerate([0, 4, 7, 9])
        ]

    a, b = map(grad, [o["F"], o["G"]])
    j = min(
        v(2 * o["m"] * w * (a[i] * b[h] - a[h] * b[i]), p)
        for i, h in combinations(range(4), 2)
    )
    n = min(
        v(form(o[t], x, 2) - (o["m"] * w * w if t == "f" else 0), p)
        for t in ("F", "G", "f")
    )
    assert n > 2 * j
    den = lcm(*(z.denominator for z in even + odd))
    # D^2 times g/k, with D = den*k. The corrected value agrees
    # modulo p^(n-j+v_p(den*k)), enough to lift a nonzero square.
    z = (form(even, x, 4) + w * form(odd, x, 3)) * den
    assert z and z.denominator == 1
    u = int(z) * den * k
    h = v(u, p)
    assert not h % 2
    precision = 3 if p == 2 else 1
    slack = n - j + v(den * k, p) - h - precision
    assert slack >= 0
    r = sqrt_mod(u // p**h, p**precision)
    assert r is not None and (int(r) ** 2 * p**h - u) % p ** (h + precision) == 0
    return slack


def verify_six(i, data):
    e, _, _, top, push = json.loads(Path(f"eta5_{i}.json").read_text())
    o, W, ks = (data[t] for t in ("model", "points", "scales"))
    assert o["m"] in push["classes"] and o["f"] == push["form"]
    assert all(o[t] == top[t] for t in ("F", "G"))
    q = geometric(o)
    even, odd, c = reconstruct(o)
    d, eta, *_ = INPUT[i]
    S = e["S"]
    vals, _ = local(o, W, even, odd, S, eta)
    A, B = e["A"], e["B"]
    V, U, K = local_classes(-2 * A, A * A - 4 * B, S, vals)
    assert V == {1, d} and ks == sorted(K)
    bad = {u: [p for p in S if hilbert(vals[p], u, p) < 0] for u in U}
    failures = [u for u, j in bad.items() if len(j) % 2]
    assert bool(K) == (not failures)
    print(i, "m", o["m"], "split prime", q, "scales", ks)
    if not K:
        assert i == 16 and o["m"] == -6853
        assert bad[170] == [3, 5, 17]
        u = min(failures, key=abs)
        print("obstruction", u, bad[u])
        return
    assert len(K) == 2 and square(Fraction(ks[0] * ks[1], d))
    assert sorted(map(int, data["direct"])) == S[1:]
    slacks = []
    for k in ks:
        assert k * vals[0] > 0
    for name, (alt, signs) in data["direct"].items():
        x, (w, b) = W[name] if alt is None else alt
        assert b == 1
        for k, s in zip(ks, signs, strict=True):
            assert s in (0, 1)
            slacks.append(direct_point(o, even, odd, int(name), x, w * (-1) ** s, k))
    print(
        "direct checks", len(slacks), "finite and two real, minimum slack", min(slacks)
    )


def verify_fibre(i):
    e = json.loads(Path(f"eta5_{i}.json").read_text())[0]
    a = json.loads(Path(f"lfour{i}_1.json").read_text())[0]["alpha"]
    docs = []
    for j in range(8):
        name = f"eta6_{i}" + (f"_{j}" if j else "") + ".json"
        data = json.loads(Path(name).read_text())
        assert len(data["scales"]) == 2
        verify_six(i, data)
        docs.append(data)
    m = [o["model"]["m"] for o in docs]
    # Identify all 8 twists above the fixed fourth model. Each pair
    # differing by B induces the same 8-class over the elliptic curve.
    for j in range(4):
        r = (a if j & 1 else 1) * (e["alpha"] if j & 2 else 1)
        assert square(m[j] * m[j + 4] * e["B"])
        assert any(square(m[0] * m[j] * r * b) for b in [1, e["B"]])
    assert all(not square(x * y) for x, y in combinations(m, 2))
    return docs


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    for i in (12, 16):
        verify(i)
        if i == 16:
            verify_six(i, json.loads(Path("eta6_16_initial.json").read_text()))
        verify_fibre(i)
