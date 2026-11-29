"""Exact independent template checks. Run with Python 3.10 or later."""

from itertools import combinations


def vertices(mask):
    while mask:
        bit = mask & -mask
        yield bit.bit_length() - 1
        mask ^= bit


def subdivision(order):
    """Closed-neighborhood bit masks for the three-edge subdivision of K_order."""
    edges = list(combinations(range(order), 2))
    count = order + 2 * len(edges)
    neighborhoods = [1 << vertex for vertex in range(count)]
    for index, (left, right) in enumerate(edges):
        middle = order + 2 * index
        for u, v in [(left, middle), (middle, middle + 1), (middle + 1, right)]:
            neighborhoods[u] |= 1 << v
            neighborhoods[v] |= 1 << u
    return neighborhoods


def exact_cover(uncovered, closed):
    """Look for pairwise disjoint closed neighborhoods partitioning the support."""
    if uncovered == 0:
        return True
    first = uncovered & -uncovered
    for block in closed:
        if block & first and block & uncovered == block:
            if exact_cover(uncovered ^ block, closed):
                return True
    return False


def check_template(order):
    graph = subdivision(order)
    excluded = covered = independence = clique = 0
    for support in range(1, 1 << len(graph)):
        closed = [graph[v] & support for v in vertices(support)]
        count = len(closed)
        if all(n.bit_count() == 1 for n in closed):
            independence = max(independence, count)
        if all(n == support for n in closed):
            clique = max(clique, count)

        # With positive block occupancies a strict inclusion makes equal
        # closed-neighborhood weight impossible, for every choice of block sizes.
        if any(a != b and (a & b) == a for a in closed for b in closed):
            excluded += 1
        else:
            # A partition into d+1-weight neighborhoods proves divisibility for
            # every regular expansion on this support. Neighborhoods cannot
            # cover across connected components, so the proof is componentwise.
            assert exact_cover(support, closed), (order, support)
            covered += 1
    assert (independence, clique) == ({3: 4, 4: 7}[order], 2)
    print(f"K{order} subdivision: {len(graph)} vertices, alpha={independence}, "
          f"omega={clique}, {excluded} supports excluded by strict inclusion, "
          f"{covered} remaining nonempty supports have a neighborhood partition.")


if __name__ == "__main__":
    check_template(3)
    check_template(4)
    p = 29
    n = (p - 1) // 2 * (16 * (p - 1) // 7)
    assert n == 896
    print("At p=29 the construction has 896 vertices.")
