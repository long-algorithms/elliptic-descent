"""Use the reduced dual basis to shorten all 16 integral polar matrices."""

from block_reduce11 import data, load, save, read, rows, I, mod


def run(stem):
    r = read(stem)
    B = load(read(stem + "_dual"))
    M = I(r["M"])
    assert abs(B.det()) == I(r["gain"])
    assert not any(mod(B * load(r["basis"]).transpose(), M).entries())
    U, q = B.transpose().inv().numer_denom()
    assert M % q == 0
    print("dual", q.bit_length(), max(x.bit_length() for x in B.entries()), flush=True)
    result = []
    for j, G in enumerate(data(12 if stem == "checkedjoin12" else 16)):
        T = (((U * G) / q) * U.transpose()) / q
        assert T == T.transpose() and all(T[k, k] % 2 == 0 for k in range(64))
        assert B.transpose() * T * B == G
        print("polar", j, max(x.bit_length() for x in T.entries()), flush=True)
        result.append([str(x) for x in T.entries()])
    save(stem + "_short", dict(dual=rows(B), forms=result))


if __name__ == "__main__":
    import sys

    if not __debug__:
        raise RuntimeError
    run(sys.argv[1])
