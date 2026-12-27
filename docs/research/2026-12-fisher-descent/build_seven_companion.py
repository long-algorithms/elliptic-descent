"""Replay seventh-stage companion construction using certified polar vectors.

Run after build_five, in the same directory as the committed lfour and dlfour
models. The new JSON files use the schema of make7.py.
"""

import json
import sys
from pathlib import Path

from build_five import polar, solve, split
from companion import companion, twist
from descent import P, block, curved, flat
from fifth import mul, quotient
from make8 import field

POLARS = {
    3: [257885126, 146611216, -321232424, -3039077],
    12: [21, -3, 26, 37],
    13: [3, 2, 3, -3],
    16: [-573, -379, 117, -398],
}


def build(i):
    P.setrand(1)
    e, c, row, lift, info = json.loads(
        Path(f"lfour{i}_{7 if i == 13 else 1}.json").read_text()
    )
    o = json.loads(Path(f"dlfour{i}_{7 if i == 13 else 1}.json").read_text())
    F, G, M, l0, k0 = companion(c, row, lift, info)
    A, B = [curved(lift[k]) for k in ("F", "G")]
    a, r, D = twist(A, B, o["D"])
    assert D == info["dual"][0]
    t = P(f"Mod(t,t^2-({D}))")
    Q = A * (a + t * r) + B
    m = o["m"]
    print(i, D, m, flush=True)
    assert e["i"] == i and m in info["classes"]
    assert all(o[key] == lift[key] for key in ("F", "G")) and o["f"] == info["form"]
    P.setrand(1)
    p = polar(Q, D, t, POLARS[i])
    assert (p.mattranspose() * Q**-1 * p)[0] == 0
    print("plane", len(str(p)), flush=True)
    J = block(flat(A), flat(B)).mattranspose().matker().mattranspose()
    V = J * M
    W = V.matinverseimage(J)
    assert V * W == J
    p, d, e, u, v, ds = split(p, F, G, W, D, t, k0, m)
    print("split", len(str(e)), flush=True)
    _, dump = field(t)
    X = solve(P.matdiagonal([1, -d, -e]), D, t)
    a, b = X[0] / X[2], X[1] / X[2]
    assert a * a - d * b * b == e
    L = a * u + d * b * v
    Z = b * u + a * v
    Z = Z / ds
    d = d * ds**2
    K = M / (k0 * m)

    def prod(x, y):
        return K * flat((x * y.mattranspose() + y * x.mattranspose()) / 2)

    W = P(o["f"]).Col() / m
    J = block(flat(A), flat(B)).mattranspose().matker().mattranspose()
    assert J * prod(l0, l0) == J * W
    H = prod(L, l0)
    V = prod(Z, l0)
    P2 = flat(p * p.mattranspose())
    assert J * (prod(L, L) - d * prod(Z, Z) - P2) == J * P2 * 0
    J = quotient(A, B)
    assert J * (mul(H, H) - d * mul(V, V) - mul(P2, W)) == J * mul(H, H) * 0
    # companion witness with explicit basis transfer
    z = {
        "D": D,
        "d": dump(d),
        "H": [dump(a) for a in H],
        "V": [dump(a) for a in V],
        "plane": [dump(a) for a in p],
        "L": [dump(a) for a in L],
        "Z": [dump(a) for a in Z],
        "F": flat(F).python(),
        "G": flat(G).python(),
        "l0": list(map(str, l0)),
        "transfer": [[str(x) for x in r] for r in K.mattranspose()],
    }
    return z


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    for i in list(map(int, sys.argv[1:])) or list(POLARS):
        z = build(i)
        output = Path(f"rebuilt-comp7_{i}.json")
        output.write_text(json.dumps(z))
        print(i, output, flush=True)
