"""Cache the two linear blocks on model two after checking the previous tangent."""

from quartic11 import save, pack, bits
from importlib import import_module
import sys

if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError
    i = int(sys.argv[1])
    b, g, _ = import_module(f"half2_{i}").normalize()
    print("blocks", i, bits([b, g]), flush=True)
    save(f"blocks11_{i}", pack([b, g]))
