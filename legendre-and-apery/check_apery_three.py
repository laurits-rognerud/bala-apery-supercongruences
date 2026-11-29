"""Finite arithmetic for the ternary Apéry tower supplement. Python 3.8+."""
from fractions import Fraction
from math import comb


def strip_three(n):
    v = 0
    while n % 3 == 0:
        n //= 3
        v += 1
    return n, v


def apery(n, modulus):
    # Track the unit parts and orders of binom(n,k) and binom(n+k,k).
    left = right = 1
    vl = vr = 0
    a = b = 1
    for k in range(1, n+1):
        l, dl = strip_three(n-k+1)
        h, dh = strip_three(n+k)
        d, dd = strip_three(k)
        inv = pow(d, -1, modulus)
        left = left*l*inv % modulus
        right = right*h*inv % modulus
        vl += dl-dd
        vr += dh-dd
        assert min(vl, vr) >= 0
        b = (b + left**2*right*pow(3, 2*vl+vr, modulus)) % modulus
        a = (a + (left*right % modulus)**2*pow(3, 2*vl+2*vr, modulus)) % modulus
    return a, b


def vector(n, modulus):
    a,b = apery(n, modulus)
    ap,bp = apery(n-1, modulus)
    return a,ap,b,bp


def reduce81(x):
    return x.numerator * pow(x.denominator, -1, 81) % 81


def endpoint_sum(s, shifted):
    beta = s-2
    eta = -Fraction(s+2, 2)
    def f(x):
        return (1-x)**2*(1+x)**s
    def zfun(x):
        if not shifted:
            return (1+x)**s
        return (1-x)**2 if s == 2 else 2*x-3
    def kfun(x):
        d1 = (f(x)-1)/x if x else beta
        return (-Fraction(beta,2)+eta*x)*zfun(x)-zfun(0)*d1
    prefix, total = 1, 0
    for b in range(1,28):
        x = Fraction(27,b)
        total = (total + prefix*reduce81(kfun(x)-kfun(0))) % 81
        prefix = prefix*reduce81(f(x)) % 81
    return total


def main():
    for n in range(20):
        direct = tuple(sum(comb(n,k)**2*comb(n+k,k)**s for k in range(n+1)) for s in (2,1))
        assert apery(n, 3**16) == tuple(x % 3**16 for x in direct)
    c = reduce81(sum(Fraction(1,k*k) for k in range(1,9) if k%3)/3)
    sums = tuple(endpoint_sum(s,h) for s,h in [(2,False),(2,True),(1,False),(1,True)])
    constant = (79,8,79,47)
    assert c == 71 and sums == (65,64,65,52)
    assert tuple(c*v % 81 for v in sums) == constant
    for r in range(2,12):
        n, d = 3**r, 3**(3*r-1)
        big = vector(n, 81*d)
        small = vector(n//3, 81*d)
        assert tuple((x-y) % (81*d) for x,y in zip(big,small)) == tuple(d*v for v in constant)
    print("All ten initial levels and the four universal endpoint sums passed.")


if __name__ == "__main__":
    main()
