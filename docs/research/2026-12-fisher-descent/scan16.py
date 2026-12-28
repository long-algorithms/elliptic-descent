from sample16 import *


class Dyad:
    def __init__(self, nf, P):
        self.nf = nf
        self.P = P
        assert int(P[2]) == 1 and int(P[3]) == 2
        self.cache = {}
        self.rings = {}

    def pair(self, x):
        v = int(gp.nfeltval(self.nf, x, self.P))
        if v not in self.rings:
            A = Z(gp.idealpow(self.nf, self.P, v + 3).python())
            D, q = R(A).inv().numer_denom()
            assert q == 2 ** (v + 3)
            j = next(j for j in range(8) if D[j, 0] % 2)
            k = next(
                k
                for k in range(8)
                if k != j
                and any((D[k, l] * D[j, 0] - D[j, l] * D[k, 0]) % 2 for l in range(8))
            )

            def row(r):
                return Z([D.tolist()[r]])

            C = Z(row(j).tolist() + row(k).tolist())
            l = next(
                l for l in range(1, 8) if (D[k, l] * D[j, 0] - D[j, l] * D[k, 0]) % 2
            )
            # choose generator satisfying w^2+w+1 mod 8
            if v == 0 or not hasattr(self, "omega"):
                e = gp.Col([int(r == l) for r in range(8)])
                one = gp.Col([1] + [0] * 7)
                w = e
                for _ in range(2):
                    w = w - (gp.nfeltmul(self.nf, w, w) + w + one)
                assert (
                    gp.nfeltval(self.nf, gp.nfeltmul(self.nf, w, w) + w + one, self.P)
                    >= 3
                )
                self.omega = Z(8, 1, list(map(int, w)))
            T = Z([eye(8).tolist()[0], self.omega.entries()]).transpose()
            H = C * T
            a, b = (R(H).inv() * R(C)).numer_denom()
            assert b % 2
            self.rings[v] = a * pow(int(b), -1, 8)
        vals = (self.rings[v] * Z(8, 1, list(map(int, x)))).entries()
        assert all(y % (2**v) == 0 for y in vals)
        return v % 2, tuple(int(y // (2**v)) % 8 for y in vals)

    def test(self, x, y):
        def mul(u, v):
            a, b = u
            c, d = v
            return ((a * c - b * d) % 8, (a * d + b * c - b * d) % 8)

        a, u = self.pair(x)
        b, v = self.pair(y)
        if a and b:
            b, v = 0, mul(mul(u, v), (-1, 0))
        key = (a, u, b, v)
        if key in self.cache:
            return self.cache[key]
        sq = {
            (mul((i, j), (i, j)), bool(i % 2 or j % 2))
            for i in range(8)
            for j in range(8)
        }
        ans = -1
        for r, s in sq:
            c, d = mul(r, mul(u, (2**a, 0)))
            for t, h in sq:
                i, j = mul(t, mul(v, (2**b, 0)))
                if (s or h) and any(z == ((c + i) % 8, (d + j) % 8) for z, _ in sq):
                    ans = 1
                    break
            if ans == 1:
                break
        self.cache[key] = ans
        return ans


def run(j, n):
    nf, *_ = field(16)
    G, S, F, W = get(j)
    primes = [
        5,
        139,
        7,
        3,
        2,
        23,
        59,
        79,
        11,
        13,
        17,
        19,
        29,
        31,
        37,
        41,
        43,
        47,
        53,
        61,
        67,
        71,
        73,
        83,
        89,
        97,
        227,
        251,
        401,
        2069,
        5981,
    ]
    PP = {p: list(gp.idealprimedec(nf, p)) for p in primes}
    dyads = [Dyad(nf, r) for r in PP[2]]
    initial = [(5, 3), (139, 3), (7, 1), (3, 6)]
    pairs = initial + [
        (p, k + 1)
        for p in primes
        for k in range(len(PP[p]))
        if (p, k + 1) not in initial
    ]
    g = [Z(6, 6, [a % 5**30 for a in h.entries()]) for h in G]
    rng = Random(1311)
    hist = Counter()
    for l in range(n):
        c = (1, 0, 0, 0) if not l else tuple(rng.randrange(-200, 201) for _ in range(4))
        if not c[0] or not any(x % 5 for x in c):
            continue
        H = section(S, F, W, *c)
        X, Y, _ = values(nf, g, H)
        P = PP[5][2]
        if (
            max(gp.nfeltval(nf, z, P) for z in (X, Y)) < 30
            and test(nf, X, Y, P) < 0
            and l
        ):
            hist[0] += 1
            continue
        X, Y, _ = values(nf, G, H)
        bad = []
        for idx, (p, k) in enumerate(pairs):
            sign = dyads[k - 1].test(X, Y) if p == 2 else test(nf, X, Y, PP[p][k - 1])
            if sign < 0:
                bad.append((p, k))
                if l:
                    break
        if not l:
            print("base", bad, flush=True)
            assert set(bad) == set(initial + [(2, 1)])
        if not bad:
            print("success", l, c, flush=True)
        hist[idx] += 1
        if sum(hist.values()) // 2000 > hist[-1]:
            hist[-1] += 1
            print("progress", l, hist, flush=True)
    print(hist, pairs[:25], flush=True)


if __name__ == "__main__":
    run(*map(int, sys.argv[1:]))
