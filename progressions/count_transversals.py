"""Count column-shaped minimum hitting sets in the near-square theorem.

For p above the theorem's threshold the count is exhaustive. At small p this
program counts the specified shapes, and does not assert that they are optimal.
Only the Python standard library is needed.
"""
from collections import Counter
from itertools import product
from math import isqrt
import argparse


def low_steps(first, excess):
    """Starts and differences of progressions that expose the left endpoint."""
    for step in range(1, (first - 1) // excess + 1):
        for index in range(excess, (first - 1) // step + 1):
            yield first - index * step, step


def count_shapes(p, excess, tail):
    k = p + excess
    if p < 3 or any(p % d == 0 for d in range(2, isqrt(p) + 1)):
        raise ValueError("p must be an odd prime.")
    if not 0 <= excess < p or not 1 <= tail < p:
        raise ValueError("Expected offsets 0 <= e < p and 1 <= t < p.")
    if excess == 0:
        return tail * p**(tail - 1) + (p - tail) * p**tail
    if k <= 2 * tail + 2:
        raise ValueError("This compressed calculation requires k > 2t+2 and t < p.")
    board = p * (k - 1) + tail
    total = 0
    for column in range(1, tail + 1):
        left_tests = list(low_steps(column, excess))
        right_tests = list(low_steps(tail + 1 - column, excess))
        obligations = [(start, step) for start, step in left_tests]
        obligations.extend((board + 1 - (start + (k - 1) * step), step)
                           for start, step in right_tests)
        full_mask = (1 << len(obligations)) - 1
        ways = {0: 1}
        for other in range(1, tail + 1):
            if other == column:
                continue
            masks = Counter({0: k - 2 * tail - 2})
            near_end = list(range(tail + 1)) + list(range(k - 1 - tail, k))
            for level in near_end:
                point = other + p * level
                mask = 0
                for i, (start, step) in enumerate(obligations):
                    distance = point - start
                    if 0 <= distance <= (k - 1) * step and distance % step == 0:
                        mask |= 1 << i
                masks[mask] += 1
            new_ways = Counter()
            for old, count in ways.items():
                for new, multiplicity in masks.items():
                    new_ways[old | new] += count * multiplicity
            ways = new_ways
        total += ways.get(full_mask, 0)
    return total


def directly_hits(p, excess, tail, marks):
    k = p + excess
    n = p * (k - 1) + tail
    for step in range(1, (n - 1) // (k - 1) + 1):
        hit_starts = {x - i * step for x in marks for i in range(k)}
        if any(start not in hit_starts for start in range(1, n - (k - 1) * step + 1)):
            return False
    return True


def direct_shape_count(p, excess, tail):
    k = p + excess
    count = 0
    for a in range(1, tail + 1):
        fixed = [a + p * j for j in range(1, k - 1)]
        others = [c for c in range(1, tail + 1) if c != a]
        for levels in product(range(k), repeat=len(others)):
            marks = fixed + [c + p * j for c, j in zip(others, levels)]
            count += directly_hits(p, excess, tail, marks)
    return count


def check():
    n_tests = 0
    for p, e in ((7, 1), (11, 1), (13, 1), (13, 2), (13, 3)):
        for t in range(1, 4):
            if p + e <= 2 * t + 2:
                continue
            assert count_shapes(p, e, t) == direct_shape_count(p, e, t)
            n_tests += 1
    # For t <= e every choice of one mark in the other tall columns works.
    for t in range(1, 5):
        assert count_shapes(23, 4, t) == t * 27**(t - 1)
    print(f"{n_tests} comparisons with all progression starts and steps, plus four closed-form checks.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("values", metavar="p/e/t", type=int, nargs="*")
    args = parser.parse_args()
    if not args.values:
        check()
    elif len(args.values) == 3:
        print(count_shapes(*args.values))
    else:
        parser.error("supply either no arguments or three integers p e t")
