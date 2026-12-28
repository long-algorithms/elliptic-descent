"""Check integral local enlargements without the eigenspace or kernel search."""

from flint import fmpz, fmpz_mat, nmod_mat
from math import isqrt
from pathlib import Path
import json


def read(name):
    return json.loads(Path(name + ".json").read_text())


def verify(start="checkedjoin16_balanced", witness="isotropic16", end="joined_iso16"):
    F = [fmpz_mat(64, 64, list(map(fmpz, r))) for r in read(start)["forms"]]
    assert len(F) == 16
    seen = set()
    gain = 1
    for p, rows in read(witness):
        assert p > 2 and p not in seen and all(p % q for q in range(2, isqrt(p) + 1))
        seen.add(p)
        V = fmpz_mat([list(map(int, r)) for r in rows])
        assert V.ncols() == 64 and V.nrows() > 0
        assert nmod_mat(V, p).rank() == V.nrows()
        for G in F:
            C = V * G
            assert all(x % p == 0 for x in C.entries())
            assert all(x % (p * p) == 0 for x in (C * V.transpose()).entries())
        gain *= p ** V.nrows()
    print(len(seen), gain, gain.bit_length())


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError
    verify()
