from sample16 import get, section
from degree4_sieve import *


def choose(i, h=0):
    t, x, j = (425, 116, 1) if i == 12 else (32, -1, 6)
    doc = read(f"last_{i}_{t}_{x}_{j}")
    S, F, L = [load(doc[k]) for k in ["S", "F", "L"]]
    if i == 16:
        _, Y, Q, W = get(j)
        assert Y == S and Q == F
        S = section(S, F, W, -89, 42 + h*(2**6*3**4*5**5*7**2*139), 93, 50)
    assert S.rank() == 3 and not any((S * F * S.transpose()).entries())
    X = S * L
    G = load(read(f"wedge64_{i}")["A"])
    C = load(read(f"quart64_{i}_5_{97 if i==12 else 18}")["L"])
    J = [Z(48, 48, r) for r in (C * G).tolist()]
    R0 = R([row for g in J for row in (R(X * g) * R(J[0]).inv()).tolist()])
    assert R0.rank() == 12
    _, R1 = dual(R0)
    save(f"eight_{i}_{425 if i==12 else (59490 if not h else 100000+h)}", dict(R=rows(R1)))
    from octic_conic64 import close

    close(i, 425 if i == 12 else (59490 if not h else 100000+h))


if __name__ == "__main__":
    choose(*map(int,sys.argv[1:]))
