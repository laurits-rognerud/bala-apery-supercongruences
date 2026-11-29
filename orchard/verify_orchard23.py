"""Verify the 23-point orchard witness using exact arithmetic in Z[t], t²=t+1.

The 16 line normals come from Cuntz, Elia and Labbé, Table 7, A(16,144)_5.
Point labels use one-based line numbers, in the same order as the table.
"""
from collections import Counter
from itertools import combinations
from typing import NamedTuple


class Golden(NamedTuple):
    """a + b t for t = (1+sqrt(5))/2."""
    a: int
    b: int

    def __add__(self, other):
        return Golden(self.a + other.a, self.b + other.b)

    def __sub__(self, other):
        return Golden(self.a - other.a, self.b - other.b)

    def __mul__(self, other):
        bd = self.b * other.b
        return Golden(self.a*other.a + bd, self.a*other.b + self.b*other.a + bd)


def inc(point, line):
    return sum((a*b for a,b in zip(point,line)), Golden(0,0)) == Golden(0,0)


def cross(p,q):
    x,y,z=p
    u,v,w=q
    return y*w-z*v, z*u-x*w, x*v-y*u


# Every entry is (a,b), representing a+b*t.
NORMALS = [
    [(1,2),(1,1),(0,1)], [(2,4),(2,2),(1,1)], [(2,2),(2,1),(1,1)],
    [(2,4),(1,3),(0,2)], [(2,4),(1,3),(1,1)], [(2,2),(2,1),(1,0)],
    [(1,2),(0,2),(0,1)], [(2,2),(1,2),(1,1)], [(2,2),(1,2),(0,1)],
    [(0,2),(0,2),(0,1)], [(0,0),(0,0),(1,0)], [(0,0),(1,0),(0,0)],
    [(0,0),(1,0),(1,0)], [(0,2),(0,1),(0,1)], [(2,2),(1,1),(0,1)],
    [(2,2),(1,1),(1,0)],
]

PAIRS = [
    (4,10),(3,7),(6,7),(8,9),(5,7),(3,8),(6,9),(5,10),
    (11,12),(1,8),(2,7),(6,12),(3,13),(11,14),(2,5),(1,3),
    (2,6),(1,2),(1,5),(2,4),(3,4),(4,9),(1,4),
]

# A(13,104)_1, Cuntz, Elia and Labbé, Table 6.
NORMALS_13 = [
    [(2,2),(2,1),(1,1)], [(2,4),(1,3),(1,1)], [(2,2),(2,1),(1,0)],
    [(1,3),(1,2),(0,1)], [(1,2),(0,2),(0,1)], [(2,2),(1,2),(0,1)],
    [(0,2),(0,2),(0,1)], [(1,1),(1,1),(1,0)], [(1,0),(1,0),(0,0)],
    [(0,0),(1,0),(0,0)], [(1,1),(1,0),(0,0)], [(2,2),(1,1),(1,0)],
    [(1,3),(0,2),(0,1)],
]


def verify_13_line_type():
    lines = [tuple(Golden(*entry) for entry in row) for row in NORMALS_13]
    vertices = set()
    for l, m in combinations(lines,2):
        p = cross(l,m)
        vertices.add(tuple(i for i, a in enumerate(lines) if inc(p,a)))
    assert Counter(map(len,vertices)) == {2:6, 3:18, 4:3}
    counts = [sum(i in v and len(v)>=3 for v in vertices) for i in range(13)]
    assert counts == [4,6,6,5,5,4,6,5,5,6,5,4,5], counts
    print("Triple-or-higher vertices per 13-line catalogue member:", counts)


def main():
    lines = [tuple(Golden(*entry) for entry in row) for row in NORMALS]
    points = [cross(lines[i-1], lines[j-1]) for i,j in PAIRS]
    zero = (Golden(0,0),)*3
    assert all(point != zero for point in points)
    assert all(cross(p,q) != zero for p,q in combinations(points,2))
    counts = [sum(inc(p,line) for p in points) for line in lines]
    assert counts == [5]*16, counts
    print("Witness point counts on all 16 lines:", counts)
    joined = [cross(p,q) for p,q in combinations(points,2)]
    line_ids = {tuple(i for i,p in enumerate(points) if inc(p,line)) for line in joined}
    counts = Counter(map(len,line_ids))
    print("Point counts per witness line:", dict(sorted(counts.items())))
    assert counts[5] == 16


if __name__ == '__main__':
    main()
    verify_13_line_type()
