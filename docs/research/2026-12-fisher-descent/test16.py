"""Mutation tests. Use only with assertions enabled."""

from copy import deepcopy

from cert16 import characters
from core16 import Q, read
from geometry16 import check_geom, check_plane, rebuild
from pairs7 import get


def reject(f, *args):
    try:
        f(*args)
    except AssertionError:
        return
    raise AssertionError(f"{f.__name__} accepted changed data")


def run():
    a = read("theta7.json")
    b = deepcopy(a)
    b["plane"][1][0][0] = str(Q(b["plane"][1][0][0]) + 1)
    reject(check_plane, b)
    b = deepcopy(a)
    b["forms"][0][1][0][1] = str(Q(b["forms"][0][1][0][1]) - 1)
    reject(check_geom, b)
    b = deepcopy(a)
    b["tangent"][0][0][0][0] = str(-Q(b["tangent"][0][0][0][0]))
    reject(check_geom, b)
    B = rebuild(a)
    T = get()[1]
    b = deepcopy(a)
    b["h"] *= -1
    reject(characters, b, B, T)
    b = deepcopy(a)
    b["chars"].pop("17")
    reject(characters, b, B, T)
    b = deepcopy(a)
    b["chars"]["17"][0][0] += 1
    reject(characters, b, B, T)
    print("Rejected six altered certificates")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    run()
