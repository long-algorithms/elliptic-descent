"""Export the smallest coefficient systems and the corresponding cumulative certificates."""

from fieldaction import forms, Z, I, save, read, rows, sys
from block_reduce11 import load
from transport_order import rational
from shrink11 import profile
from math import prod


def run(i):
    assert i in (12, 16)
    if i == 12:
        doc = read("square_step12")
        V, W = [load(doc[k]) for k in ("dual", "change")]
        assert abs(V.det()) == I(518255307493918521686741) ** 16 and abs(W.det()) == 1
    else:
        doc = read("integral_system16")
        V, W = [rational(doc[k]).numer_denom()[0] for k in ("dual", "change")]
        assert all(rational(doc[k]).numer_denom()[1] == 1 for k in ("dual", "change"))
    G = [Z(64, 64, list(map(I, r))) for r in doc["forms"]]
    assert len(G) == 16 and V.det() and W.det()
    assert all(
        t == t.transpose() and all(not t[j, j] % 2 for j in range(64)) for t in G
    )
    assert W * Z([g.entries() for g in forms(i)]) == Z(
        [(V.transpose() * t * V).entries() for t in G]
    )
    print(
        "polar bits",
        prod(profile(G)).bit_length(),
        "entry bits",
        max(z.bit_length() for t in G for z in t.entries()),
        flush=True,
    )
    for j in range(4):
        save(
            f"compact_{i}_{j}",
            [
                [int(T[a, b]) for a in range(64) for b in range(a, 64)]
                for T in G[4 * j : 4 * j + 4]
            ],
        )
    save(f"compact_map{i}", dict(dual=rows(V), change=rows(W)))
    old = read(f"balanced_system{i}")
    out = dict(
        dual=rows(V * load(old["dual"])),
        change=rows(W * load(old["change"])),
        forms=doc["forms"],
    )
    if i == 12:
        assert out == read("square_final12")
    else:
        save("integral_final16", out)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError
    run(int(sys.argv[1]))
