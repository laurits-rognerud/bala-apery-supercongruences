"""Exhaustive count of unitary perfect numbers with up to ten odd prime divisors.

Python 3. No packages, outside theorems, numerical cutoffs or timeouts are
needed. The sieve is only a speed optimization. Beyond it, trial division is
still exact. Run "python check_factor_counts.py" to reproduce the theorem.
"""
from array import array
from bisect import bisect_left, bisect_right
from functools import cache
from math import gcd, isqrt, prod

SIEVE_LIMIT = 3_000_000
spf = array("I", range(SIEVE_LIMIT + 1))
for p in range(2, isqrt(SIEVE_LIMIT) + 1):
    if spf[p] == p:
        for j in range(p * p, SIEVE_LIMIT + 1, p):
            if spf[j] == j:
                spf[j] = p
primes = [p for p in range(2, SIEVE_LIMIT + 1) if spf[p] == p]
small_powers = []
for p in primes:
    q = p
    while q <= SIEVE_LIMIT:
        small_powers.append(q)
        q *= p
small_powers.sort()


def smallest_prime(n):
    if n <= SIEVE_LIMIT:
        return spf[n]
    for p in primes:
        if p*p > n:
            return n
        if n % p == 0:
            return p
    for d in range(primes[-1] + 2, isqrt(n) + 1, 2):
        if n % d == 0:
            return d
    return n


@cache
def prime_power(n):
    if n < 2:
        return None
    p = smallest_prime(n)
    e = 0
    while n % p == 0:
        e += 1
        n //= p
    return (p, e) if n == 1 else None


@cache
def factor(n):
    out = []
    while n > 1:
        p = smallest_prime(n)
        e = 0
        while n % p == 0:
            e += 1
            n //= p
        out.append((p, e))
    return tuple(out)


def smooth_numbers(bases, lower, upper):
    """Numbers in [lower, upper] whose prime divisors all occur in bases."""
    result = [1]
    for p in bases:
        new = []
        for value in result:
            while value <= upper // p:
                value *= p
                new.append(value)
        result.extend(new)
    return (v for v in result if lower <= v <= upper)


def eligible_powers(forced, chosen, remaining, lower, upper):
    if len(forced) >= remaining - 1:
        candidates = set()
        for p, e in forced.items():
            q = p**e
            while q <= upper:
                if q >= lower:
                    candidates.add(q)
                q *= p
        if len(forced) == remaining - 1:
            # If the next base is new, every further slot is already forced.
            # Consequently every prime divisor of q+1 is selected or forced.
            pool = set(chosen) | set(forced) | {2}
            candidates.update(y-1 for y in smooth_numbers(pool, lower+1, upper+1))
        return sorted(candidates)
    if upper <= SIEVE_LIMIT:
        return small_powers[bisect_left(small_powers, lower):bisect_right(small_powers, upper)]
    return range(lower, upper + 1)


def classify(odd_count, prefix=()):
    target = odd_count + 1
    solutions = set()
    nodes = 0
    pairs = 0

    def search(values, chosen, incoming, A, B):
        """A/B in lowest terms is the remaining required abundance ratio."""
        nonlocal nodes, pairs
        nodes += 1
        slots = target - len(values)
        lower = max(values[-1]+1 if values else 2, B//(A-B)+1)
        forced = {p:e for p,e in incoming.items() if p not in chosen and e > 0}
        if 2 not in chosen:
            forced[2] = max(1, incoming[2] + slots-1)
        elif incoming[2] + slots > chosen[2]:
            return
        if len(forced) > slots:
            return

        if slots == 2:
            pairs += 1
            # If (1+1/y)(1+1/z)=A/B and D=A-B, then
            # (D*y-B)(D*z-B)=A*B. Its prime support is already known.
            support = set(chosen) | set(incoming)
            residual = A*B
            divisors = [1]
            for p in support:
                e = 0
                while residual % p == 0:
                    residual //= p
                    e += 1
                divisors += [d * p**i for d in divisors for i in range(1,e+1)]
            assert residual == 1
            D = A-B
            for d in divisors:
                if d*d > A*B or (d+B) % D:
                    continue
                y = (d+B)//D
                if y < lower or (A*B//d + B) % D:
                    continue
                z = (A*B//d + B)//D
                fy, fz = prime_power(y), prime_power(z)
                if not fy or not fz or z <= y:
                    continue
                p, h = fy[0], fz[0]
                if p==h or p in chosen or h in chosen or 2 not in (set(chosen)|{p,h}):
                    continue
                result = values+(y,z)
                assert prod(q+1 for q in result) == 2*prod(result)
                solutions.add(result)
            return

        def enough(next_min):
            # Constrain each forced base to its least eligible power >= next_min.
            floors = [next_min] * (slots-len(forced))
            for p, e in forced.items():
                q = p**e
                while q < next_min:
                    q *= p
                floors.append(q)
            return B*prod(q+1 for q in floors) >= A*prod(floors)

        if not enough(lower):
            return
        lo = hi = lower
        while enough(hi):
            hi *= 2
        while hi > lo+1:
            mid = (lo+hi)//2
            if enough(mid):
                lo = mid
            else:
                hi = mid
        for q in eligible_powers(forced, chosen, slots, lower, lo):
            if len(values) < len(prefix) and q != prefix[len(values)]:
                continue
            option = prime_power(q)
            if not option:
                continue
            p, e = option
            if p in chosen or e < forced.get(p,0):
                continue
            new_incoming = incoming.copy()
            for r, v in factor(q+1):
                new_incoming[r] = new_incoming.get(r,0) + v
            new_chosen = dict(chosen)
            new_chosen[p] = e
            if any(new_chosen.get(r,v) < v for r,v in new_incoming.items()):
                continue
            aa, bb = A*q, B*(q+1)
            if aa > bb:
                g = gcd(aa, bb)
                search(values+(q,),new_chosen,new_incoming,aa//g,bb//g)

    search((), {}, {2:-1}, 2, 1)
    return sorted(solutions), nodes, pairs


if __name__ == "__main__":
    found = set()
    for k in range(1,11):
        sols, nodes, pairs = classify(k)
        found.update(prod(s) for s in sols)
        print(f"{k:2} odd bases: {nodes:7} nodes, {pairs:4} last-pair searches, {sols}",flush=True)
    assert found == {6,60,90,87360}
    known = (3,7,11,13,19,37,79,109,157,313,625,262144)
    # This is a positive control for the terminal step, not a claim that every
    # eleven-base case has been checked.
    control, _, _ = classify(11, prefix=known[:-2])
    assert known in control
    print("The separate eleven-base positive control recovered the fifth example.")
