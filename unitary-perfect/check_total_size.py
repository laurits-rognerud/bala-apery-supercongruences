"""Separate certificate for unitary perfect numbers up to the specified total size.

This search uses a product limit on N, exact rational inequalities, small-prime
valuation caps, and an optimistic limit on the number of remaining components.
SymPy proposes factorizations and the verifier certifies them with Lucas witnesses.
"""
import sys
from functools import cache
from math import gcd, isqrt, prod
from sympy import factorint, isprime, primerange

argument = sys.argv[1] if len(sys.argv)>1 else '10^36'
LIMIT = 10**int(argument[3:]) if argument.startswith('10^') else int(argument)
BOX = max(3, isqrt(LIMIT))
A_FIRST = int(sys.argv[2]) if len(sys.argv)>2 else 1
A_LAST = int(sys.argv[3]) if len(sys.argv)>3 else BOX.bit_length()-1
EARLY = (3,5,7)
P0 = tuple(primerange(3,1000))
HITS=[]

@cache
def prove_prime(n):
    if n < 10000:
        return n >= 2 and all(n % d for d in range(2,isqrt(n)+1))
    # This call filters obvious composites. A positive result is certified
    # below using Lucas's criterion and a recursively proved factorization.
    if not isprime(n):
        return False
    pred = factors(n-1)
    for g in range(2,n):
        if pow(g,n-1,n) != 1:
            return False
        if all(gcd(pow(g,(n-1)//p,n)-1,n)==1 for p,_ in pred):
            return True
    return False

@cache
def factors(n):
    f=tuple((int(p),int(e)) for p,e in factorint(n).items())
    assert prod(p**e for p,e in f)==n and all(prove_prime(p) for p,e in f)
    return f

@cache
def options(p):
    records=[]
    q=p
    while q<=BOX:
        succ=q+1
        v2=(succ & -succ).bit_length()-1
        sig=[]
        for s in EARLY:
            n=succ;e=0
            while n%s==0:n//=s;e+=1
            sig.append(e)
        records.append((q,v2,tuple(sig)))
        q*=p
    return tuple(records)

@cache
def cheapest_unknown(p,caps,emin):
    """Smallest eligible power, after using capacities for early primes."""
    for q,v,ds in options(p)[emin-1:]:
        if all(d<=c for d,c in zip(ds,caps)):
            return q
    return 0

@cache
def first_optional(caps):
    # Powers with base > 997 are all > 997; using repeatedly 997 as necessary
    # safely overestimates their abundancy and underestimates their size.
    out=[]
    for p in P0:
        q=cheapest_unknown(p,caps,1)
        if q and q<997:out.append((q,p))
    return sorted(out)

def for_a(a):
    seed=2**a
    nodes=0
    def go(chosen,supply,used2,n,sigma):
        nonlocal nodes
        nodes+=1
        rem=a+1-used2
        if n>LIMIT or sigma>2*n or rem<0:return
        if any(chosen.get(p,e)<e or e>len(options(p)) for p,e in supply.items()):return
        pending={p:e for p,e in supply.items() if p not in chosen}
        if len(pending)>rem:return
        # Every future factor may consume at most the actual residual available
        # at a fixed small prime. Truncating high caps to the unconstrained value
        # preserves a necessary condition and improves cache reuse.
        caps=tuple(min(2,chosen[p]-supply.get(p,0)) if p in chosen and chosen[p]-supply.get(p,0)<2 else 1+LIMIT.bit_length() for p in EARLY)
        req=[]
        for p,e in pending.items():
            q=cheapest_unknown(p,caps,e)
            if not q:return
            req.append(q)
        mn=n*prod(req)
        if mn>LIMIT:return
        # Each required power is at least its q above. For extra components
        # their admissible minima are distinct prime bases. Take the smallest
        # minima first to maximize the ratio and minimize the resulting product.
        aa=sigma*prod(q+1 for q in req);bb=2*n*prod(req)
        free=rem-len(req)
        for q,p in first_optional(caps):
            if free==0:break
            if p in chosen or p in pending:continue
            if mn*q>LIMIT:
                free=0;break
            aa*=q+1;bb*=q;mn*=q;free-=1
        while free and mn*997<=LIMIT:
            aa*=998;bb*=997;mn*=997;free-=1
        if aa<bb:return
        unassigned_early=next((p for p in EARLY if p not in chosen),None)
        if unassigned_early is not None:
            p=unassigned_early
            if p not in pending:
                new=dict(chosen);new[p]=0
                go(new,supply,used2,n,sigma)
        elif pending:
            p=max(pending,key=lambda j:(pending[j]-len(options(j)),j))
        else:
            if rem==0 and sigma==2*n and all(chosen[p]==supply.get(p,0) for p in chosen):
                HITS.append(n)
                print('solution',n,flush=True)
            return
        emin=max(1,supply.get(p,0))
        for e,(q,v,dem) in enumerate(options(p)[emin-1:],emin):
            if n*q>LIMIT:break
            if used2+v>a+1 or any(d>c for d,c in zip(dem,caps)):continue
            newsupply=dict(supply)
            for s,t in factors((q+1)>>v):newsupply[s]=newsupply.get(s,0)+t
            new=dict(chosen);new[p]=e
            go(new,newsupply,used2+v,n*q,sigma*(q+1))
    go({},dict(factors(seed+1)),0,seed,seed+1)
    return nodes

if __name__=='__main__':
    assert LIMIT>=9
    total=0
    for a in range(A_FIRST,min(A_LAST+1,BOX.bit_length())):
        nj=for_a(a);total+=nj
        print('a',a,'nodes',nj,flush=True)
    print('total bound',LIMIT,'nodes',total,'solutions',sorted(HITS),flush=True)
