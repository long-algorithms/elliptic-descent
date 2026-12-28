"""Check the two ninth signs and their two normalizations each."""

from mixed16 import prepare, run
from check_star2_16 import second, normalize
from finish16 import finish
from vertical16 import calc
from residual16 import test


def verify():
    b, g, _ = normalize()
    coeff = second(b, g)
    data = prepare(coeff)
    partial = run(data)
    assert len(partial) == 2
    answers = {}
    for scale, I in calc(coeff):
        out = []
        for j in (0, 1):
            direct = test(data, scale, I, j)
            out.append(finish(scale, I, j, direct))
        assert out[0] == out[1]
        answers[scale] = partial[scale] * out[0]
        print(
            "Ninth pairing", scale, partial[scale], out[0], answers[scale], flush=True
        )
    assert set(answers) == set(data) and len(set(answers.values())) == 1


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    verify()
