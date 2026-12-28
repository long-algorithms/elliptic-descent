"""Exhaustive search on the new fourth models, in their stored coordinates."""
import json
from jet_search import search
from check_eta4 import verify

if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    for i, p, e in [(12, 23, 4), (16, 67, 3)]:
        verify(i)
        data = json.load(open(f"eta5_{i}.json"))
        assert p not in data[0]["S"]
        forms = [data[3][k] for k in ("F", "G")]
        print(i, p, e, search(forms, p, e, 10**8), flush=True)
