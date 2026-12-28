"""Build 8-coverings from the second 4-coverings. Run one row per process."""

import json
import argparse
from pathlib import Path
from build_five import construct, rescale, sf
from find_c5 import candidates, evalq, label, P, val, finite as witness, real
from pushout import cons
from check_local import finite, local
from check_four import label as cls, local_classes

VECTORS = {12: [105, -85, -128, -92], 16: [-3, -22, 18, -4]}


def extra(i, ks, o, W):
    """Try changing the sign of w, then change the point below it if necessary."""
    E, H, c = cons(o)
    E, H = [u / c for u in E], [u / c for u in H]
    m = o["m"]
    z = {}
    for p in map(int, W):
        if not p:
            continue
        x, (w, _) = W[str(p)]

        def signs(x, w):
            return [cls(finite(o, [x, [w * s, 1]], E, H, p), p) for s in [1, -1]]

        need = [cls(k, p) for k in ks]
        a = signs(x, w)
        if all(b in a for b in need):
            z[str(p)] = [None, [a.index(b) for b in need]]
            continue
        n = 255 if p == 2 else 135
        for j, x in enumerate(candidates(o["F"], o["G"], p, n, x)):
            y = evalq(o["f"], x)
            if not y or label(y, p) != label(m, p) or val(y, p) + 8 > n:
                continue
            v = P(y) / m
            t = int(v.valuation(p)) // 2
            u = v / P(p) ** (2 * t)
            w = int((u + P(f"O({p}^{n})")).sqrt().lift()) * p**t
            try:
                a = signs(x, w)
            except AssertionError:
                continue
            if all(b in a for b in need):
                print(i, p, "found", j, flush=True)
                z[str(p)] = [[x, [w, 1]], [a.index(b) for b in need]]
                break
        else:
            raise ValueError((i, p))
    return z


def build(i, initial=False, j=0):
    source = Path(f"eta5_{i}.json")
    e, _, _, h, doc = json.loads(source.read_text())
    A, B, S = e["A"], e["B"], e["S"]
    if j:
        assert not initial
        a = json.loads(Path(f"lfour{i}_1.json").read_text())[0]["alpha"]
        o = json.loads(Path(f"eta6_{i}.json").read_text())["model"]
        r = sf((a if j & 1 else 1) * (e["alpha"] if j & 2 else 1))
        if (abs(sf(r * o["m"] * B)) < abs(sf(r * o["m"]))) != bool(j & 4):
            r = sf(r * B)
        o = rescale(o, r)
    else:
        o = construct(i, source, VECTORS[i])
        if i == 16 and not initial:
            o = rescale(o, 325682615470)
    m = o["m"]
    assert m in doc["classes"]
    f, g, h0 = o["F"], o["G"], o["f"]
    W = {"0": real(f, g, h0, m)}
    for p in e["S"][1:]:
        W[str(p)] = witness(
            f, g, h0, m, p, 256 if p == 2 and i == 12 else 135, doc["ws"][str(p)]
        )
    ev, od, c = cons(o)
    vals, _ = local(o, W, [v / c for v in ev], [v / c for v in od], S, e["alpha"])
    _, _, scales = local_classes(-2 * A, A * A - 4 * B, S, vals)
    if initial:
        assert i == 16 and not scales
        return dict(model=o, points=W, scales=[])
    assert len(scales) == 2
    ks = sorted(scales)
    return dict(model=o, points=W, scales=ks, direct=extra(i, ks, o, W))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("row", choices=[12, 16], type=int)
    parser.add_argument(
        "--initial", action="store_true", help="replay the failed branch on row 16"
    )
    a = parser.parse_args()
    if a.initial and a.row != 16:
        parser.error("only row 16 has an initial branch")
    for j in range(1 if a.initial else 8):
        suffix = "_initial" if a.initial else (f"_{j}" if j else "")
        name = f"eta6_{a.row}{suffix}.json"
        data = build(a.row, a.initial, j)
        encoded = json.dumps(data, separators=(",", ":")) + "\n"
        Path("replay_" + name).write_text(encoded)
        assert encoded == Path(name).read_text()
        print("reproduced", name)
