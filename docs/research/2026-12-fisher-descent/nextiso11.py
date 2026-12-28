from block_reduce11 import read, I, Z, mod, save, rows
from primeblock11 import halfstep
from index64 import small
from shrink11 import kernel

F = [Z(64, 64, [I(x) for x in r]) for r in read("joined_iso16")["forms"]]
for p, V in read("isotropic16"):
    dims = small(F, p)
    print(p, len(V), dims, flush=True)
    if dims:
        J = halfstep(F, I(p))
        if J is not None:
            print("more", p, flush=True)
