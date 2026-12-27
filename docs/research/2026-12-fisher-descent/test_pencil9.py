"""Mutation tests for the auxiliary quadric on entry 12 and both third models."""

import contextlib
import io
from copy import deepcopy
from unittest.mock import patch

import pencil9
import third9


def reject(call, label):
    try:
        with contextlib.redirect_stdout(io.StringIO()):
            call()
    except AssertionError:
        print("rejected", label, flush=True)
        return
    raise AssertionError("accepted " + label)


def test():
    read = pencil9.read
    original = read("pencil9_12")
    for field, indices in [
        ("fixed", (0, 0)),
        ("factor", (3, 0, 0)),
        ("spaceL", (0, 0, 0)),
        ("point", (0, 0, 0)),
        ("rank_two", (1, 0, 0)),
        ("norm_form", ("a_short", 0, 0)),
        ("norm_solution", (0, 0, 0)),
    ]:
        data = deepcopy(original)
        v = data["0"][field]
        for j in indices[:-1]:
            v = v[j]
        j = indices[-1]
        v[j] = str(pencil9.Q(v[j]) + 1)

        def changed(stem, data=data):
            return data if stem == "pencil9_12" else read(stem)

        with patch.object(pencil9, "read", changed):
            reject(lambda: pencil9.test(12, 0), field)
    for i in [12, 16]:
        for k in (0, 9):
            a = third9.load(i)
            a[k][4][2] += 1
            reject(lambda i=i, a=a: third9.check(i, a), f"third model {i} column {k}")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    test()
