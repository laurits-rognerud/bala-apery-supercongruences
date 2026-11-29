"""Check Bala's twelve combinations and the four Apéry defects from binomial sums.

Run with Python 3.8 or later. The largest default prime power is 200,000.
"""
from argparse import ArgumentParser
from functools import lru_cache
from math import comb, isqrt


def stripped(value, p):
    exponent = 0
    while value % p == 0:
        exponent += 1
        value //= p
    return value, exponent


def apery(n, p, precision):
    modulus = p**precision
    prime_powers = [p**i for i in range(precision)] + [0]
    numerator = denominator = 1
    numerator_order = denominator_order = 0
    b = a = 1
    for k in range(n):
        lower, lower_order = stripped(k+1, p)
        left, left_order = stripped(n-k, p)
        right, right_order = stripped(n+k+1, p)
        inv_lower = pow(lower, -1, modulus)
        # Accumulate the unit parts of binom(n,k+1) and binom(n+k+1,k+1).
        numerator = numerator * left * inv_lower % modulus
        denominator = denominator * right * inv_lower % modulus
        numerator_order += left_order-lower_order
        denominator_order += right_order-lower_order
        assert numerator_order >= 0 and denominator_order >= 0
        unit = numerator*numerator % modulus * denominator % modulus
        exp = 2*numerator_order + denominator_order
        b += unit*prime_powers[min(exp, precision)]
        a += (unit*denominator % modulus)*prime_powers[min(exp+denominator_order, precision)]
    return a % modulus, b % modulus


@lru_cache(maxsize=256)
def vector(n, p, precision):
    a, b = apery(n, p, precision)
    ap, bp = apery(n-1, p, precision)
    return a, ap, b, bp


def combinations(v, mod):
    a, ap, b, bp = v
    return tuple(value % mod for value in (
        a + 7*ap, pow(a, 5, mod)*pow(ap, 7, mod),
        b + bp, pow(b, 3, mod)*bp,
        5*a - 14*b, pow(a, 25, mod)*pow(b, -42, mod),
        5*ap - 2*bp, pow(ap, 5, mod) - pow(bp, 2, mod),
        5*a + 14*bp, pow(a, 25, mod)*pow(bp, 14, mod),
        5*ap + 2*b, pow(ap, 5, mod)*pow(b, 6, mod),
    ))


def main(max_index, max_prime):
    base = (5, 1, 3, 1)
    levels = prime_levels = 0
    for p in range(5, max_prime+1):
        if any(p % j == 0 for j in range(2, isqrt(p)+1)):
            continue
        assert combinations(vector(p, p, 5), p**5) == combinations(base, p**5)
        prime_levels += 1
        r, n = 2, p*p
        while n <= max_index:
            precision = 3*r+3
            mod = p**precision
            big, small = vector(n, p, precision), vector(n//p, p, precision)
            harmonic_mod = n*p**3
            harmonic = sum(pow(k, -2, harmonic_mod) for k in range(1, n) if k % p) % harmonic_mod
            assert harmonic % n == 0
            c = harmonic//n
            diff = tuple((x-y) % mod for x, y in zip(big, small))
            predicted_twice = tuple((n**3*c*t) % mod for t in (-14, 2, -5, 5))
            assert tuple(2*x % mod for x in diff) == predicted_twice, (p, r, diff, predicted_twice)
            assert combinations(big, mod) == combinations(small, mod), (p, r)
            levels += 1
            r += 1
            n *= p
    # Recompute the sole finite proof case using exact integers and math.comb.
    def direct(n):
        sums = [sum(comb(n, k)**2*comb(n+k, k)**s for k in range(n+1)) for s in (2, 1)]
        return tuple(sums)
    for n in (4, 5, 24, 25):
        assert tuple(x % 5**9 for x in direct(n)) == apery(n, 5, 9)
    print(f"{levels} prime-power levels, {4*levels} defect components, "
          f"{12*levels} higher combination congruences and {12*prime_levels} prime-level congruences passed.")
    print("The four exact binomial evaluations at p=5, r=2 also agree.")


if __name__ == "__main__":
    args = ArgumentParser(description=__doc__)
    args.add_argument("--max-index", type=int, default=200000)
    args.add_argument("--max-prime", type=int, default=101)
    options = args.parse_args()
    main(options.max_index, options.max_prime)
