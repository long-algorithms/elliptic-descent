from degree4_sieve import *


def build_cover():
    s = read("curve4_12_424")
    J, T, B = [load(s[n]) for n in ("J", "T", "B")]
    E = load(read("pol4_12_424")["E"])
    assert not any(Z(E.tolist()[2:]).entries())
    X = load(read("wedge_map_12")["X"])
    U = Z(T.tolist() + E.tolist()[:2]) * Z(J.tolist()[:12]) * X
    U = prim(U)
    save("pencil12map", rows(U))
    L = load(read("quart64_12_5_97")["L"])
    D = load(read("wedge64_12")["A"])
    N = load(read("octic_12_128")["N"])
    g, h = [Z(48, 48, r) for r in (L * D).tolist()[:2]]
    a = Z(48, 48, (N * D).tolist()[0])
    Q = prim((R(J * h) * R(g).inv() * R(a * J.transpose())).numer_denom()[0])
    out = []
    for m in (B, Q):
        u = Z([r[:12] for r in m.tolist()[:12]])
        out.append(
            sum(
                (
                    ((T + t * E) * u * (T + t * E).transpose()).entries()
                    for t in (0, 1, -1)
                ),
                [],
            )
        )
    save("pencil12forms", rows(Z(out)))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError
    build_cover()
