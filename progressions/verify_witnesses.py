"""Check progression-free subsets by two independent finite enumerations. Python 3."""
from pathlib import Path
import json

def direct_check(n, k, elements):
    points = set(elements)
    if len(points) != len(elements) or not all(1 <= x <= n for x in points):
        raise ValueError("The witness must be a subset of the stated interval.")
    checked = 0
    for step in range(1, (n - 1) // (k - 1) + 1):
        for start in range(1, n - (k - 1) * step + 1):
            checked += 1
            if all(start + j * step in points for j in range(k)):
                raise ValueError((start, step))
    return checked

def bitset_check(n, k, elements):
    bits = sum(1 << (x - 1) for x in elements)
    for step in range(1, (n - 1) // (k - 1) + 1):
        starts = bits
        for j in range(1, k):
            starts &= bits >> (j * step)
        if starts:
            raise ValueError(("bitset witness contains a progression", step))

if __name__ == "__main__":
    rows = json.loads(Path(__file__).with_name("witnesses.json").read_text())
    for row in rows:
        n, k, size = row["N"], row["k"], row["size"]
        elements = row["elements"]
        if len(elements) != size:
            raise ValueError("Incorrect claimed cardinality")
        count = direct_check(n, k, elements)
        bitset_check(n, k, elements)
        print(f"r_{k}({n}) >= {size}, all {count} progressions checked")
