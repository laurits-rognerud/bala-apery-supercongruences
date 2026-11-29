"""Check the two finite incidence tables in the proof that r(22,5)=14.

Standard-library Python 3.9+ suffices. The upper-bound computation uses the
15 line normals from Cuntz, Elia and Labbé, Table 7, A(15,132)_2.
Completeness of the simplicial-arrangement classification is an external theorem.
"""
from collections import Counter
from itertools import combinations
from math import gcd


WITNESS = (
    (0, 1260), (0, 2520), (1260, -2520), (1260, -1260), (630, 0),
    (630, 630), (420, 840), (420, 1260), (315, 945), (840, -420),
    (840, 0), (630, 315), (504, 504), (504, 756), (945, -945),
    (756, -252), (756, 0), (630, 210), (540, 540), (720, 0),
    (560, 420), (700, 0),
)

NORMALS = (
    (1, 1, 3), (1, 2, 4), (1, 1, 2), (1, 0, 0), (1, 2, 3),
    (2, 3, 4), (1, 1, 1), (1, 3, 4), (1, 2, 2), (1, 1, 0),
    (1, 2, 1), (0, 1, 2), (0, 1, 3), (0, 1, 0), (0, 1, 1),
)


def cross(a, b):
    """Cross product in canonical integer projective coordinates."""
    u, v, w = a
    x, y, z = b
    t = (v*z - w*y, w*x - u*z, u*y - v*x)
    sign = 1 if next(value for value in t if value) > 0 else -1
    scale = sign * gcd(*t)
    return tuple(value // scale for value in t)


def incident(point, line):
    return sum(p*l for p, l in zip(point, line)) == 0


def main():
    affine = [(x, y, 1) for x, y in WITNESS]
    assert len(set(affine)) == 22
    lines = {cross(a, b) for a, b in combinations(affine, 2)}
    histogram = Counter(sum(incident(p, l) for p in affine) for l in lines)
    assert histogram == {2: 58, 3: 9, 4: 1, 5: 14}
    print("Point counts per witness line:", dict(sorted(histogram.items())))

    vertices = {cross(a, b) for a, b in combinations(NORMALS, 2)}
    degrees = {p: sum(incident(p, l) for l in NORMALS) for p in vertices}
    assert Counter(degrees.values()) == {2: 12, 3: 13, 4: 9}
    marked = [p for p, degree in degrees.items() if degree >= 3]
    histogram = Counter(sum(incident(p, l) for p in marked) for l in NORMALS)
    assert histogram == {4: 3, 5: 9, 6: 3}
    print("Triple-or-higher vertices per catalogue line:", dict(sorted(histogram.items())))


if __name__ == "__main__":
    main()
