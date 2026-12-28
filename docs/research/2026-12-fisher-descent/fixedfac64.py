from degree4_sieve import *


def run(i, t):
    d = read(f"pol4_{i}_{t}")
    g = int(d["g"], 16)
    s = read(f"curve4_{i}_{t}")
    H = double(load(s["T"]))
    A = H * load(s["B"]) * H.transpose()
    D = A.snf()
    ps = []
    for q in sorted(coprime([int(D[j, j]) for j in range(12)] + [g])):
        if g % q:
            continue
        print("start", q.bit_length(), flush=True)
        for p, e in gp.factor(q).python():
            assert gp.isprime(p)
            ps.append(p)
            while g % p == 0:
                g //= p
            print("p", p, flush=True)
    assert g == 1
    save(f"fixedfac_{i}_{t}", list(map(str, ps)))


if __name__ == "__main__":
    run(*map(int, sys.argv[1:]))
