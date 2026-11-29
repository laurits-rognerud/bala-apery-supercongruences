"""Exhaustive classification with eleven distinct odd primes (or a given count).

Compile make_sieve.cpp and run it with arguments "64000000 cache64" first.
The sieve accelerates finite ranges. Larger intervals always fall back on a
full integer scan. SymPy supplies factors beyond the sieve; each prime in
those factorizations is certified recursively before the factors are used.
"""
from functools import cache
from math import gcd, prod
from pathlib import Path
import sys

import numpy as np
from sympy import factorint

root = Path(__file__).resolve().parent
stem = str(root / 'cache64')
spf = np.memmap(stem+'.spf', dtype='uint32', mode='r')
omega = np.memmap(stem+'.omega', dtype='uint8', mode='r')
powers = np.sort(np.fromfile(stem+'.pp', dtype='uint32'))
limit = len(spf)-1
assert len(omega) == limit+1


@cache
def certified_prime(p):
    if p <= limit:
        return p >= 2 and int(spf[p]) == p
    factors = factor(p-1)
    for g in range(2,p):
        if pow(g,p-1,p) != 1:
            return False
        if all(gcd(pow(g,(p-1)//t,p)-1,p)==1 for t in factors):
            return True
    return False


@cache
def factor(n):
    if n > limit:
        result = {int(p):int(e) for p,e in factorint(n).items()}
        assert prod(p**e for p,e in result.items()) == n
        assert all(e>=1 and certified_prime(p) for p,e in result.items())
        return result
    result = {}
    while n > 1:
        p = int(spf[n])
        result[p] = result.get(p,0)+1
        n //= p
    return result


@cache
def prime_power(q):
    if q < 2:
        return None
    if q <= limit:
        p = int(spf[q])
        e = 0
        while q%p == 0:
            q //= p
            e += 1
        return (p,e) if q == 1 else None
    factors = factor(q)
    return next(iter(factors.items())) if len(factors)==1 else None


def candidates(lower, upper, forced, chosen, free, caps):
    pool = set(chosen) | set(forced) | {2}
    if free <= 1:
        result = set()
        for p,v in forced.items():
            q = p**v
            while q <= upper:
                if q >= lower:
                    result.add(q)
                q *= p
        if free == 1:
            smooth = [1]
            for p in pool:
                extra = []
                for q in smooth:
                    while q <= (upper+1)//p:
                        q *= p
                        extra.append(q)
                smooth.extend(extra)
            result.update(q-1 for q in smooth if lower+1 <= q <= upper+1)
        return sorted(result)
    if upper >= limit:
        return range(lower,upper+1)
    i,j = powers.searchsorted([lower,upper+1])
    if j-i < 20:
        return powers[i:j].tolist()
    values = powers[i:j].astype(np.int64)
    successors = values+1
    new_bases = omega[successors].astype(np.int16)
    for p in pool:
        if p <= upper+1:
            new_bases -= successors%p == 0
    eligible = np.ones(len(values), dtype=bool)
    for modulus in caps:
        if modulus <= upper+1:
            eligible &= successors%modulus != 0
    bases = spf[values]
    forced_base = np.zeros(len(values), dtype=bool)
    for p in forced:
        if p <= upper:
            forced_base |= bases==p
    for p in chosen:
        if p <= upper:
            eligible &= bases!=p
    # A new base takes one of the freely available slots; none of the
    # distinct new prime factors of its successor can equal this base.
    eligible &= new_bases <= free-1+forced_base.astype(np.int16)
    return values[eligible].tolist()


def classify(odd_count):
    visited = pairs = 0
    solutions = set()

    def search(chosen_values, chosen, incoming, A, B):
        nonlocal visited,pairs
        visited += 1
        slots = odd_count+1-len(chosen_values)
        lower = max(chosen_values[-1]+1 if chosen_values else 2, B//(A-B)+1)
        forced = {p:v for p,v in incoming.items() if p not in chosen and v>0}
        if 2 not in chosen:
            forced[2] = max(1,incoming[2]+slots-1)
        elif incoming[2]+slots > chosen[2]:
            return
        free = slots-len(forced)
        if free < 0:
            return

        if slots == 2:
            pairs += 1
            residual = A*B
            divisors = [1]
            for p in set(chosen)|set(incoming):
                e = 0
                while residual%p == 0:
                    residual //= p
                    e += 1
                divisors += [d*p**i for d in divisors for i in range(1,e+1)]
            assert residual == 1
            D = A-B
            for d in divisors:
                if d*d > A*B or (d+B)%D or (A*B//d+B)%D:
                    continue
                y,z = (d+B)//D,(A*B//d+B)//D
                if y < lower or z <= y:
                    continue
                fy,fz = prime_power(y),prime_power(z)
                if not fy or not fz:
                    continue
                p,h = fy[0],fz[0]
                if p==h or p in chosen or h in chosen or 2 not in set(chosen)|{p,h}:
                    continue
                solution = chosen_values+(y,z)
                assert prod(q+1 for q in solution)==2*prod(solution)
                solutions.add(solution)
                print('solution',prod(solution),solution,flush=True)
            return

        pool = set(chosen)|set(forced)|{2}
        caps = [p**(e-incoming.get(p,0)+1) for p,e in chosen.items() if p!=2]
        # Reject individually impossible choices among the first eight powers
        # of each forced base. All still higher powers remain eligible.
        forced_options = []
        for p,v in forced.items():
            q = p**v
            while q < lower:
                q *= p
            first = []
            for _ in range(8):
                if (all((q+1)%m for m in caps)
                    and (q>10**8 or len(set(factor(q+1))-pool)<=free)):
                    first.append(q)
                q *= p
            forced_options.append((p,first,q))

        def enough(bound):
            floors = [bound]*free
            for p,first,next_power in forced_options:
                q = next((q for q in first if q>=bound),next_power)
                while q < bound:
                    q *= p
                floors.append(q)
            return B*prod(q+1 for q in floors) >= A*prod(floors)

        if not enough(lower):
            return
        lo = hi = lower
        while enough(hi):
            hi *= 2
        while hi>lo+1:
            mid = (hi+lo)//2
            if enough(mid):
                lo=mid
            else:
                hi=mid
        for q in candidates(lower,lo,forced,chosen,free,caps):
            if any((q+1)%m==0 for m in caps):
                continue
            choice = prime_power(q)
            if not choice:
                continue
            p,e = choice
            if p in chosen or e < forced.get(p,0):
                continue
            updated = incoming.copy()
            for t,v in factor(q+1).items():
                updated[t] = updated.get(t,0)+v
            selected = dict(chosen)
            selected[p] = e
            if any(selected.get(t,v)<v for t,v in updated.items()):
                continue
            aa,bb = A*q,B*(q+1)
            if aa>bb:
                g = gcd(aa,bb)
                search(chosen_values+(q,),selected,updated,aa//g,bb//g)

    search((),{},{2:-1},2,1)
    print(odd_count,'odd bases;',visited,'nodes;',pairs,'final-pair searches;',len(solutions),'solutions.')
    return solutions


if __name__ == '__main__':
    k = int(sys.argv[1]) if len(sys.argv)>1 else 11
    solutions = classify(k)
    if k==11:
        assert {prod(s) for s in solutions} == {146361946186458562560000}
    if k==10:
        assert not solutions
