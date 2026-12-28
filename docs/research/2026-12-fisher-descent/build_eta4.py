"""Rebuild the second 4-covering and its fifth pushout, one row per process."""

import json
from descent import (
    P,
    sf,
    slist,
    ev,
    label,
    samples,
    step3,
    reps,
    image,
    normform,
    offset4,
    assign,
    model4,
    reduce_model,
    flat,
    project,
)
from fifth import other, mat, push, curved, real_label, finite_label
import witnesses as wi
from check_four import forms as verify, places, target
from reduce_jet import Z as Zmat, I, sat, cand, sub
from math import gcd


def reduce_top(h):
    P = Zmat([h["F"], h["G"]])
    L = I
    for _ in range(42):
        opts = list(cand(P, 2))
        if not opts:
            break
        k, T, Q = max(opts, key=lambda z: z[0])
        if not k:
            break
        L = (L * T).transpose().lll().transpose()
        P = sat(sub(Zmat([h["F"], h["G"]]), L), 2)[0]
    print("minimize", L.det())
    R = sub(Zmat(h["map"]), L)
    d = gcd(*map(int, R.entries()))
    h["F"], h["G"] = [list(map(int, row)) for row in P.tolist()]
    h["map"] = [[int(x) // d for x in row] for row in R.tolist()]


def runeta(i):
    obj = json.load(open(f"lfour{i}_1.json"))[0]
    curve = obj["curve"]
    e = P.ellinit(curve)
    for l, (f, p) in enumerate(P.ell2cover(e)):
        W = P.simplify(4 * (p[0] * P("y^2") - e.elltors()[2][0][0] * f))
        if P.core(W.pollead()) == {12: -6571815, 16: 26093989}[i]:
            break
    else:
        raise ArithmeticError
    Q = list(map(int, P.Vec(f)))
    W = list(map(int, P.Vec(W)))
    data = {
        "translated": True,
        "curve": curve,
        "forms": [[Q, W]],
        "witnesses": [{}],
        "i": i,
        "j": l,
        "alpha": sf(W[0]),
        "S": obj["S"],
        "A": obj["A"],
        "B": obj["B"],
    }
    A, B = target(data, json.load(open("curves10.json"))[i - 1])
    S = slist(A, B)
    for p in S:
        seed = next(
            (
                [a, b]
                for a, b in [(1, 0), (0, 1)] + [(j, 1) for j in range(-12, 13)]
                if ev(Q, a, b) and label(ev(Q, a, b), p) == 0
            ),
            None,
        )
        if seed is None:
            seed = next(
                [a, b]
                for a, b in samples(Q, p, [0, 1])
                if ev(Q, a, b) and label(ev(Q, a, b), p) == 0
            )
        data["witnesses"][0][str(p)] = seed
    print("witness", data["witnesses"], flush=True)
    pair, R, sol = step3(data, 0)
    print(i, "sol", len(sol), sol[:6], flush=True)
    reps0 = reps(data, 0, pair, R, S, sol)
    groups = {p: image(-2 * A, A * A - 4 * B, p) for p in S}
    for k in sol:
        if k != {12: 30634997757, 16: 23984040609417}[i]:
            continue
        Z = normform(pair, R, k)
        off = offset4(reps0, k, Z[5], groups)
        lifts = assign(S, groups, off)
        print("k", k, "lifts", lifts, flush=True)
        if not lifts:
            continue
        h = lifts[0]
        f, g, maps = model4(h, Z)
        F, G, T = reduce_model(f, g)
        rec = [
            data,
            dict(p=pair, conic=R.python()),
            dict(k=k, push=flat(Z[5] / 2).python()),
            dict(
                h=h, F=flat(F).python(), G=flat(G).python(), map=project(F, G, T, maps)
            ),
        ]
        return rec
    raise ValueError("selected lift not reproduced")


def get(i):
    data = runeta(i)
    E, C, k, h = data

    reduce_top(h)
    dual = other(C["p"], mat(C["conic"]), k["k"])
    D, X, Y = dual
    doc = push(C, k, h, dual)
    doc["dual"] = [D, X.python()[0], Y.python()[0]]
    data.append(doc)
    verify(data, E["S"][1:])
    f, g = h["F"], h["G"]
    F, G = curved(f), curved(g)
    w = {"0": wi.real(f, g)}
    S = E["S"]
    off = {0: real_label(w["0"], f, g, doc["form"])}
    for p in S[1:]:
        print("local", p, flush=True)
        v = wi.finite(F, G, p, via_leaves=p >= 17)
        off[p], w[str(p)] = finite_label(p, v, f, g, doc["form"])
    A, B = E["A"], E["B"]
    sol = assign(S, {p: image(A, B, p) for p in S}, off)
    doc.update(classes=sol, ws=w)
    places(data)
    print("sol", sol[:4], len(sol))
    json.dump(data, open(f"replay_eta5_{i}.json", "w"), indent=1)


if __name__ == "__main__":
    import argparse

    if not __debug__:
        raise RuntimeError("enable assertions")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("row", type=int, choices=(12, 16))
    get(parser.parse_args().row)
