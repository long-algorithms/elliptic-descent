"""Audit and apply the quadratic-component witnesses in the first enlarged coordinates."""

from audit_iso11 import verify as localcheck
from apply_iso11 import run
from audit_joined11 import verify as globalcheck
from index64 import small
from block_reduce11 import read, Z, I

if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError
    args = ("joined_iso16", "quadiso16", "joined_quad16")
    localcheck(*args)
    run(*args)
    globalcheck(*args)
    F = [Z(64, 64, [I(x) for x in a]) for a in read(args[2])["forms"]]
    for p, r in read(args[1]):
        print(p, len(r), small(F, p), flush=True)
