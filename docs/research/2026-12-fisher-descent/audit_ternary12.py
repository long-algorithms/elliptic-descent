"""Cross-check local symbols with PARI and certify two rational Witt indices."""

from flint import fmpq_mat as R, fmpz_mat as Z
from cypari2 import Pari
from check_reduce2 import K, L, M, entries, congruence, read, inputs, verify
from ternary12 import (
    check,
    restriction,
    primitive,
    local,
    hilbert,
    valuation,
    leg,
    primes,
)

pari = Pari()
pari.allocatemem(128 * 1024**2, silent=True)


def diagonal(H, reverse=False):
    # Products of consecutive minors represent the diagonal modulo squares.
    r = H.tolist()
    if reverse:
        r = [row[::-1] for row in r[::-1]]
    a = 1
    for j in range(1, len(r) + 1):
        b = int(Z([row[:j] for row in r[:j]]).det())
        assert b
        yield a * b
        a = b


def obstruction(H, p):
    m = H.nrows() // 2
    assert H.nrows() == 2 * m and H == H.transpose()
    i, u = valuation((-1) ** m * int(H.det()), p)
    assert i % 2 == 0 and leg(u, p) == 1
    for rev in (False, True):
        v = list(diagonal(H, rev))
        # Bilinearity reduces quadratic symbol count to linear.
        a = 1
        eps = 1
        for b in v:
            k = hilbert(a, b, p) if not rev else int(pari.hilbert(a, b, p))
            eps *= k
            a *= b
            # Keep the square class at p small
            e, u = valuation(a, p)
            a = (u % p) * p ** (e % 2)
        assert eps == -1
    print(H.nrows(), "variables, signed determinant valuation", i, "Hasse -1 at", p)


def flags(B, S):
    T = [[L(*[K(*v) for v in x]) for x in row] for row in read("transfer_basis12")]
    directions = [[M(t) * y for t in row] for row in T for y in (M(1), M(0, 856047))]
    H = congruence(B, directions)
    F, G = [primitive([[entries(a)[j] for a in row] for row in H])[0] for j in (4, 5)]

    def flat(U):
        return R([[v for x in row for v in entries(x)] for row in U])

    U = flat(directions)
    J = flat(S) * U.inv()
    X = Z(read("rational14_12"))
    assert X.rank() == 14 and X.transpose() * F * X == Z(14, 14)
    Y = X.transpose() * G * X
    assert J.rank() == 5 and J * R(G) * J.transpose() == R(5, 5)
    assert R(X.transpose().tolist() + J.tolist()).rank() == 14
    obstruction(F, 5)
    obstruction(Y, 13)
    print("Witt indices 14 and 5 for the specified rational restrictions")


def run():
    _, B = verify(*inputs())
    S, D = check(B, read("plane2_12"))
    flags(B, S)
    assert all(pari.isprime(p) for p in primes())
    for t in (59, 103):
        rows = read(f"ternary12_{t}")
        H, _ = restriction(D, rows)
        a, b, c = diagonal(H, True)
        bad = [p for p in primes() if pari.hilbert(-a * b, -a * c, p) == -1]
        assert bad == local(H)[0]
        for i in (0, 5, 9):
            rows[i][1] += 1
            try:
                restriction(D, rows)
            except AssertionError:
                pass
            else:
                raise AssertionError("corruption accepted")
            rows[i][1] -= 1
        print(t, "reversed diagonal and PARI agree, three mutations rejected")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    run()
