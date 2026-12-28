from sample16 import *
from flint import fmpz


def run(n):
    nf, *_ = field(16)
    s = read("halfdet16")
    E = load(s["E"])
    g = int(s["g"])
    t = monotonic()
    for h in range(n):
        step = 2**6 * 3**4 * 5**5 * 7**2 * 139
        x = 42 + h * step
        w, y, z = -89, 93, 50
        a = (w, x, y, z)
        b = mat(
            (
                Z(
                    [
                        [
                            w * w,
                            w * x,
                            w * y,
                            w * z,
                            x * x,
                            y * y,
                            z * z,
                            x * y,
                            x * z,
                            y * z,
                        ]
                    ]
                )
                * E
            ).transpose()
        )[0]
        d, r = divmod(abs(int(gp.nfeltnorm(nf, b))), g)
        assert not r and d
        for p in (2, 3, 5, 7, 59, 139):
            while d % p == 0:
                d //= p
        if h % 100 == 0:
            print(h, d.bit_length(), monotonic() - t, flush=True)
        if fmpz(d).is_probable_prime():
            print("hit", h, a, d.bit_length(), monotonic() - t, flush=True)
            save(f"likely16_{h}", dict(x=list(map(str, a)), p=hex(d)))


if __name__ == "__main__":
    run(int(sys.argv[1]))
