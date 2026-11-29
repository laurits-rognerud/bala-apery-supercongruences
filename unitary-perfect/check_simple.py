"""Integer certificate for a lower bound on a 3-free unitary perfect number.

Python 3 standard library. Run without arguments. The certificate constructs a
finite valuation-budget tree and verifies an upper bound at each of its leaves.
"""
from collections import Counter, defaultdict
from functools import cache
from heapq import nlargest
from math import isqrt, prod
import sys

# K limits simple (exponent-one) odd prime factors only. Such factors get
# a baseline log(1+1/X). Repeated components receive no baseline.
K = int(sys.argv[1]) if len(sys.argv)>1 else 4000
X = 150000
SCALE = 10**12
ORDER = [7, 13, 5, 19, 31, 37, 43, 11, 17, 61, 67, 73, 79, 97, 23, 109,
         127, 139, 151, 157, 163, 181, 193, 199, 211]


@cache
def log_interval(q):
    """Integer lower and upper bounds for SCALE * log(1+1/q), q >= 1."""
    t = 2 * q + 1
    # log(1+1/q) = 2 * sum_{j>=0} 1/[(2j+1)t^(2j+1)].
    # With t>=3 the first omitted term times 1/(1-t^-2) bounds the tail.
    terms = 14
    lower = sum(2 * SCALE // ((2*j+1) * t**(2*j+1)) for j in range(terms))
    tail_num = 2 * SCALE * t * t
    tail_den = (2*terms+1) * t**(2*terms+1) * (t*t-1)
    tail_ceil = (tail_num + tail_den - 1) // tail_den
    return lower, lower + terms + tail_ceil


def primes_below(limit):
    sieve = bytearray([1]) * limit
    sieve[:2] = bytes(2)
    for i in range(2, isqrt(limit-1)+1):
        if sieve[i]:
            sieve[i*i::i] = bytes(len(sieve[i*i::i]))
    return [p for p in range(2,limit) if sieve[p]]


def first_exponent(p):
    return 1 if p % 3 == 1 else 2


# Prime ordering affects only the size of the certificate tree. Every split is binary.
extra = [p for p in primes_below(2000) if p >= 5 and p not in ORDER]
extra.sort(key=lambda p:p**first_exponent(p))
ORDER.extend(extra[:100-len(ORDER)])

def valuation(q, p):
    v = 0
    while q % p == 0:
        q //= p
        v += 1
    return v


CUTOFF_LO, CUTOFF_HI = log_interval(X)
LOG2_LO = log_interval(1)[0]
EVEN_HI = log_interval(2**64)[1]
POWERS = defaultdict(list)
for p in primes_below(X):
    if p < 5:
        continue
    step = first_exponent(p)
    multiplier = p**step
    q = multiplier
    while q < X*X:
        score = log_interval(q)[1] - (CUTOFF_LO if q == p else 0)
        demands = {r: valuation(q+1, r) for r in ORDER if (q+1) % r == 0}
        POWERS[p].append((q, score, demands))
        q *= multiplier


def node_bound(low, high):
    """None means contradiction. Otherwise bound log(sigma*(N)/N)*SCALE."""
    cap = {p: first_exponent(p) for p in low}
    forced_bonus = 0
    required = defaultdict(int)
    for p in low:
        _, score, demands = POWERS[p][0]
        forced_bonus += score
        for r, use in demands.items():
            required[r] += use
            if r in cap:
                cap[r] -= use
    if any(value < 0 for value in cap.values()):
        return None
    # Repeated components on p<X with q>=X^2 contribute at most X/X^2.
    # Those on p>=X contribute at most sum_{n>=X} n^-2 <= 1/(X-1).
    value = EVEN_HI + K*CUTOFF_HI + forced_bonus + SCALE//X + SCALE//(X-1) + 2
    upgrades = defaultdict(list)
    for p, options in POWERS.items():
        if p in low:
            continue
        # Group an option by the first capped prime it consumes. Its group
        # then has room for at most cap[r] selected options across all bases.
        free = 0
        candidates = []
        minimum = p**required.get(p,0)
        for q, score, demands in options[int(p in high):]:
            if q < minimum:
                continue
            if any(use > cap.get(r, use) for r, use in demands.items()):
                continue
            group = next((r for r in demands if r in cap), None)
            if group is None:
                free = max(free, score)
            else:
                candidates.append((group, score))
        value += free
        for r, score in candidates:
            if score > free:
                upgrades[r].append(score - free)
    return value + sum(sum(nlargest(cap[r], a)) for r, a in upgrades.items())


counts = Counter()
successful_leaf_bounds = []
def walk(depth, low, high):
    value = node_bound(low, high)
    counts['nodes'] += 1
    if value is None:
        counts['contradictions'] += 1
        return
    if value < LOG2_LO:
        counts['upper-bound leaves'] += 1
        successful_leaf_bounds.append(value)
        return
    if depth == len(ORDER):
        raise RuntimeError(f'Unresolved branch: low={low}, high={high}')
    p = ORDER[depth]
    walk(depth+1, low | {p}, high)
    walk(depth+1, low, high | {p})


if __name__ == '__main__':
    # A preliminary check independent of any published numerical bound.
    # If a = v_2(N) <= 64, parity and the 2-adic balance give r <= a.
    minima = sorted(options[0][0] for options in POWERS.values())
    assert len(minima) >= 64
    for a in range(2, 65, 2):
        assert (2**a+1)*prod(q+1 for q in minima[:a]) < 2**(a+1)*prod(minima[:a])
    walk(0, set(), set())
    # Simple prime factors must be 1 modulo 3 and use distinct bases.
    rmin = K+1
    # Every odd component is at least p^first_exponent(p). The rmin smallest
    # such numbers are in our list, since its largest is strictly below X.
    minima = sorted(options[0][0] for options in POWERS.values())
    assert len(minima) >= rmin
    simple_minima=sorted(p for p in POWERS if p%3==1)
    assert len(simple_minima)>=rmin
    Nmin = 2**rmin * prod(simple_minima[:rmin])
    # No decimal conversion of giant integers, even if Python limits it.
    decimal_exponent = (Nmin.bit_length()-1) * 30103 // 100000
    while Nmin < 10**decimal_exponent:
        decimal_exponent -= 1
    while Nmin >= 10**(decimal_exponent+1):
        decimal_exponent += 1
    print(dict(counts))
    print('largest terminal log upper bound:', max(successful_leaf_bounds), '/', SCALE)
    print('certified log(2) lower bound:', LOG2_LO, '/', SCALE)
    print(f'At least {rmin} exponent-one odd primes; N > 10^{decimal_exponent}.')
