from section_field16 import *
from time import monotonic

now = monotonic()


def resid(t):
    y = p.norm(f(t)) / I3
    assert p.denominator(y) == 1
    y = int(y)
    for a in primes:
        while not y % a:
            y //= a
    return y


def tryit(t):
    y = resid(t)
    if p.ispseudoprime(y):
        print("candidate", t, y.bit_length(), flush=True)
        bad = [h for h in primes for P in p.idealprimedec(nf, h) if not test(t, P)]
        print("bad", bad, flush=True)
        if not bad:
            json.dump([t, str(y)], open("chosen_b16_replay.json", "w"))
            return True


if __name__ == "__main__":
    for j in range(150000):
        if j % 2500 == 0:
            print(j, resid(j).bit_length(), round(monotonic() - now, 2), flush=True)
        if tryit(-(j + 1) // 2 if j % 2 else j // 2):
            break
