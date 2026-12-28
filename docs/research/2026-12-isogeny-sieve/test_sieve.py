"""Regression tests. Run with Python assertions enabled."""
from cypari2 import Pari
from isogeny_sieve import _bits, _odd_line, bound


def run():
    gp = Pari()
    gp("setrand(42)")
    for A, B in [(0, 0), (2, 1), (-4, 4)]:
        try:
            bound(A, B, gp)
        except ValueError:
            pass
        else:
            raise AssertionError("singularity missed")
    checked = exact = local = 0
    for A in range(-9, 10):
        for B in range(-25, 26):
            C = A*A - 4*B
            if not B or not C:
                continue
            r = bound(A, B, gp)
            assert r == bound(-2*A, C, gp)
            assert r == bound(36*A, 1296*B, gp)
            minimal = gp.ellinit([0, A, 0, B, 0])
            lo, hi = map(int, minimal.ellrank(0)[:2])
            assert r >= lo, (A,B,lo,r)
            exact += int(lo == hi)
            checked += 1
    # Force both-square cases at odd primes. The true line then contains
    # the image of the displayed nonzero two-torsion point at x = p*t.
    for p in (3,5,7,11,13,17,19,23,29,31,53,107):
        for t in range(1,p):
            for u in (t+p, 4*t, 9*t, p*p*t):
                if t == u or (u*t) % p == 0 and u != p*p*t:
                    continue
                a,b = -p*(u+t),p*p*u*t
                # Avoid a nonsquare product if p divides the constant 4 or 9.
                if _bits(b,p):
                    continue
                assert _odd_line(a,b,p,gp) == {0,_bits(p*t,p)}
                local += 1
    print(checked, "models,", exact, "matching PARI upper and lower bounds")
    print(local, "odd-prime torsion-line checks")
    print("Singular inputs rejected. Scaling and dual invariance passed.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Assertions required")
    run()
