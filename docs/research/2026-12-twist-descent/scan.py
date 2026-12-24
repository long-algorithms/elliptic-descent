import json, subprocess, time, sys
from descent8 import query

for path in sys.argv[1:]:
    data = json.load(open(path))
    g = data.get("graph", data)
    a = g["rows"]
    start = time.perf_counter()
    out = subprocess.check_output(
        ["./sweep"], input=" ".join(map(str, [len(a)] + a)), text=True
    )
    print(path, time.perf_counter() - start, flush=True)
    for line in out.splitlines():
        c, k, b = map(int, line.split())
        print(c, k, b, query(g, b), flush=True)
