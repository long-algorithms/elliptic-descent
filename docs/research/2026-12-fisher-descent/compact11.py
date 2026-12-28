"""Power basis with one denominator and inversion by quadratic norms."""

from flint import fmpz_mat, fmpq_poly as Poly, fmpq_mat as Mat, fmpq as Q


def flat(x):
    if isinstance(x, Q):
        return [x]
    return flat(x.a) + flat(x.b)


def compact(F, x):
    # Work with a single common denominator per element.
    n = len(flat(x))
    assert n in (4, 8)
    t = F(0, 1) if n == 4 else F(type(x.a)(0, 1), 1)
    powers = [F(1)]
    for _ in range(n):
        powers.append(t * powers[-1])
    T = Mat([flat(v) for v in powers[:-1]])
    U = T.inv()

    def to_poly(x):
        return Poly((Mat([flat(x)]) * U).tolist()[0])

    f = Poly([0] * n + [1]) - to_poly(powers[-1])

    def linear_transform(A):
        B, b = A.numer_denom()

        def act(y):
            h = y.numer()
            nums = (fmpz_mat([[h[i] for i in range(n)]]) * B).tolist()[0]
            return Poly(nums) / (b * y.denom())

        return act

    # Flip only on the currently active subfield. After each norm the
    # upper coefficients vanish, so the next flip is an automorphism there.
    flips = []
    for bit in ([4, 2, 1] if n == 8 else [2, 1]):
        C = Mat(
            [[int(i == j) * (-1 if i & bit else 1) for i in range(n)] for j in range(n)]
        )
        flips.append(linear_transform(T * C * U))

    class Field:
        __slots__ = ("v",)

        def __init__(self, z):
            if isinstance(z, Poly):
                self.v = z
            elif isinstance(z, Field):
                self.v = z.v
            elif isinstance(z, F):
                self.v = to_poly(z)
            else:
                self.v = Poly([z])

        def __eq__(self, z):
            return self.v == Field(z).v

        def __neg__(self):
            return Field(-self.v)

        def __add__(self, z):
            return Field(self.v + Field(z).v)

        __radd__ = __add__

        def __sub__(self, z):
            return Field(self.v - Field(z).v)

        def __mul__(self, z):
            w = self.v * Field(z).v
            return Field(w % f if w.degree() >= n else w)

        __rmul__ = __mul__

        def __truediv__(self, z):
            y = Field(z)
            if y.v.degree() < 0:
                raise ZeroDivisionError
            if y.v.degree() == 0:
                return Field(self.v / y.v[0])
            w = Field(1)
            for flip in flips:
                c = Field(flip(y.v))
                w = w * c
                y = y * c
            assert y.v.degree() == 0
            return self * Field(w.v / y.v[0])

        def coords(self):
            return (Mat([[self.v[i] for i in range(n)]]) * T).tolist()[0]

    return Field


def convert(F, U, V, A, B, S, k):
    M = compact(F, A[0])

    def pack(t):
        return [M(x) for x in t]

    return M, list(map(pack, U)), list(map(pack, V)), pack(A), pack(B), pack(S), M(k)
