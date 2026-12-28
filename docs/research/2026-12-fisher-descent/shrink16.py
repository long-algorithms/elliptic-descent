"""Clear the common fractional ideal of the K-coefficients by a short multiplier."""

from trace16 import d, Q, read
from flint import fmpq_mat as Mat, fmpz_mat as Z
from math import lcm, isqrt
from quartic9 import quadratic
import json

K = quadratic(d)


def compress(z):
    s = [K(*row) for row in z["coeff"]]
    R = [q for t in s for q in [(t.a, d * t.b), (t.b, t.a)]]
    n = lcm(*(int(x.denominator) for v in R for x in v))
    H = Z([[int(x * n) for x in v] for v in R]).hnf()
    S = Mat([[H[i, j] for j in (0, 1)] for i in (0, 1)]).inv().transpose() * n
    D = lcm(*(int(q.denominator) for q in S.entries()))
    assert D == 1
    m = isqrt(d)
    U = Z([[int(S[i, 0]), m * int(S[i, 1])] for i in (0, 1)]).lll()
    a = K(Q(U[0, 0]), Q(U[0, 1], m))
    b = K(*z["beta"]) / (a * a)

    def pair(x):
        return [str(x.a), str(x.b)]

    z["coeff"] = [pair(a * t) for t in s]
    z["beta"] = pair(b)
    return z


if __name__ == "__main__":
    z = compress(read("trace_raw16"))
    print([len(a) for a, b in z["coeff"]], len(z["beta"][0]))
    with open("trace_reduced16.json", "w") as file:
        json.dump(z, file, indent=2)
        file.write("\n")
