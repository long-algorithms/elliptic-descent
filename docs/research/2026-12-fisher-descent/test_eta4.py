"""Negative controls for the eta certificates. Do not modify archived data."""
import json
from copy import deepcopy
from pathlib import Path
from tempfile import TemporaryDirectory
from check_four import audit
from check_eta4 import verify, INPUT


def negative_controls(i):
    verify(i)
    data = json.loads(Path(f"eta5_{i}.json").read_text())
    with TemporaryDirectory() as folder:
        path = Path(folder) / "mutated.json"
        (Path(folder) / "curves10.json").write_bytes(Path("curves10.json").read_bytes())
        for name in ("map", "local", "scales", "pushout"):
            trial = deepcopy(data)
            if name == "map":
                trial[3]["map"][0][0] += 1
            elif name == "local":
                trial[4]["ws"]["2"] = [1, 0, 0, 0]
            elif name == "scales":
                trial[4]["classes"].pop()
            else:
                trial[4]["form"][0] += 1
            path.write_text(json.dumps(trial))
            try:
                audit(path)
            except AssertionError:
                continue
            raise AssertionError(f"accepted corrupted {name} for {i}")
    original = INPUT[i]
    d, eta, x, y, z, t = original
    INPUT[i] = d, eta, x, -y, z, t
    try:
        verify(i)
    except AssertionError:
        print(i, "all five negative controls rejected")
    else:
        raise AssertionError("accepted conjugate input")
    finally:
        INPUT[i] = original


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    for i in (12, 16):
        negative_controls(i)
