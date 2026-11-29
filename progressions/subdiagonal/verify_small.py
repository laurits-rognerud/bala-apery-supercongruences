"""Exhaust the four smaller primes for w_2(p+2;p-1), using only Python 3."""
from functools import cache
from itertools import combinations


@cache
def singleton_runs(k, length):
    """List possible point coordinates relative to the start of a row run."""
    candidates = []

    def extend(points, last_offset):
        if len(points) == length:
            candidates.append(tuple(points))
            return
        row_start = len(points) * k
        for offset in range(1, last_offset + 1):
            points.append(row_start + offset)
            if all(
                len({x % width for x in points[-width:]}) == width
                for width in range(2, len(points) + 1)
            ):
                extend(points, offset)
            points.pop()

    extend([], k)
    return candidates


def verify_board(p, n):
    k, budget = p + 2, p - 2
    rows = n // k
    surplus = budget - rows
    assert surplus in (0, 1)

    # Bit i represents one k-term arithmetic progression, in order of
    # increasing step and then increasing first term.
    coverage = [0] * (n + 1)
    bit = 1
    for step in range(1, (n - 1) // (k - 1) + 1):
        for start in range(1, n - (k - 1) * step + 1):
            for j in range(k):
                coverage[start + j * step] |= bit
            bit <<= 1
    full = bit - 1

    def run_choices(start_row, size):
        for relative in singleton_runs(k, size):
            points = tuple(start_row * k + x for x in relative)
            mask = 0
            for x in points:
                mask |= coverage[x]
            yield points, mask

    winners = []
    checked = 0
    for points, mask in run_choices(0, rows):
        tails = range(rows * k + 1, n + 1) if surplus else [0]
        for tail in tails:
            checked += 1
            if (mask | coverage[tail]) == full:
                winners.append(points + ((tail,) if tail else ()))

    if surplus:
        for row in range(rows):
            row_points = range(row * k + 1, (row + 1) * k + 1)
            doubles = [
                ((x, y), coverage[x] | coverage[y])
                for x, y in combinations(row_points, 2)
            ]
            right = tuple(run_choices(row + 1, rows - row - 1))
            for lp, lm in run_choices(0, row):
                for rp, rm in right:
                    missing = full ^ (lm | rm)
                    for pair, cover in doubles:
                        checked += 1
                        if missing & cover == missing:
                            winners.append(lp + pair + rp)
    return checked, winners


if __name__ == '__main__':
    for p in (7, 13, 19, 23):
        cutoff = p * (p - 1) + 4
        canonical = tuple(2 + p * i for i in range(1, p - 1))
        for n, expected in ((cutoff - 1, [canonical]), (cutoff, [])):
            examined, winners = verify_board(p, n)
            print(f'p={p}, N={n}, candidates={examined}, winners={len(winners)}',
                  flush=True)
            assert winners == expected, winners
