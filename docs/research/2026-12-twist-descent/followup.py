"""Run expensive PARI follow-up only when explicitly requested."""

import sys
import json
from itertools import combinations
from bench import A
from descent8 import P, curve, query

if __name__ == "__main__":
    mode = sys.argv[1]
    P.allocatemem(1600000000 if mode == "peak" else 256000000)
    with open("family.json") as fp:
        g = json.load(fp)
    e = curve(A)
    ctx = e.ellrankinit()
    if mode == "peak":
        masks = [191669517]
    elif mode == "small":
        masks = [sum(1 << i for i in subset) for subset in combinations(range(20), 4)]
    elif mode == "first20":
        masks = [130923]
    else:
        raise ValueError("choose peak, small or first20")
    for m in masks:
        info = query(g, m)
        if info["sel2"] < 4:
            continue
        print(info, flush=True)
        result = P.ellrank([ctx, e.elltwist(info["twist"])])
        print(result, flush=True)
        if mode == "peak" and (
            info["twist"] != 150935331576915334515836407456947121
            or list(map(int, result[:3])) != [0, 0, 8]
        ):
            raise ArithmeticError("peak result changed")
        if int(result[1] + result[2]) != info["sel2"]:
            raise ArithmeticError("direct profile mismatch")
