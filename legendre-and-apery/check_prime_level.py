"""Check the prime-level draft on every prime from 5 through 50.

Run with Python 3.8+ (standard library). Harmonic indices increase strictly.
All arithmetic is exact. The expected failure at p=5 is tested explicitly.
"""

from functools import lru_cache
from fractions import Fraction as F
from math import comb, factorial, isqrt, prod


@lru_cache(None)
def harmonic(n, exponents):
    """Sum of 1/(i1^a1 ... id^ad) for 1 <= i1 < ... < id <= n."""
    if not exponents:
        return F(1)
    if len(exponents) > n:
        return F(0)
    return (harmonic(n - 1, exponents)
            + harmonic(n - 1, exponents[:-1]) / n**exponents[-1])


def elementary(n, j):
    return harmonic(n, (1,) * j)


def residue(value, modulus):
    value = F(value)
    return value.numerator * pow(value.denominator, -1, modulus) % modulus


def equal(label, left, right):
    if left != right:
        raise AssertionError(f'{label}: got {left}, expected {right}')


def congruent(label, left, right, modulus):
    equal(f'{label} mod {modulus}', residue(left - right, modulus), 0)


def apery(n, s):
    return sum(comb(n, k)**2 * comb(n + k, k)**s for k in range(n + 1))


# name, binomial power, index shift, (constant, linear, quadratic) of Z, w
ROWS = (
    ('A', 2, 0, (1, 2, 1), F(-7)),
    ('shifted A', 2, -1, (1, -2, 1), F(1)),
    ('B', 1, 0, (1, 1, 0), F(-5, 2)),
    ('shifted B', 1, -1, (-3, 2, 0), F(5, 2)),
)


@lru_cache(None)
def compositions(n, m):
    """Sum 1/(a1 ... am) over ordered positive parts with total n."""
    if m == 0:
        return F(n == 0)
    return sum((compositions(n - k, m - 1) / k for k in range(1, n + 1)), F(0))


def composition_checks(p, h12, h13, h112):
    n = p - 1
    for total in range(1, p + 1):
        for m in range(1, 5):
            equal('ordered compositions', total*compositions(total, m),
                  factorial(m)*elementary(total - 1, m - 1))
    two_part = sum(compositions(k, 2) / k for k in range(1, p))
    equal('two-part regrouping', two_part, 2*h12)
    three_part = sum(compositions(k, 3) / k for k in range(1, p))
    equal('three-part regrouping', three_part, 6*h112)
    t = sum(compositions(k, 2) / (p - k)**2 for k in range(1, p))
    congruent('three-part correction', t, 2*h13, p)
    congruent('two-part expansion', 2*h12, -compositions(p, 3) - p*t, p**2)
    congruent('three-part expansion', 6*h112, -compositions(p, 4), p)
    if p >= 7:
        congruent('two-part reduction', 2*h12, -6*elementary(n, 2)/p, p**2)
        congruent('three-part reduction', 6*h112, -24*elementary(n, 3)/p, p)


def check(p):
    n = p - 1
    h1, h2, h3, h4 = (harmonic(n, (j,)) for j in range(1, 5))
    h12, h13, h22, h112 = (harmonic(n, a) for a in ((1, 2), (1, 3), (2, 2), (1, 1, 2)))
    e2, e3, e4 = (elementary(n, j) for j in (2, 3, 4))
    plus = prod(1 + F(p, k) for k in range(1, p))
    minus = prod(1 - F(p, k) for k in range(1, p))
    equal('minus product', minus, 1)
    equal('plus product', plus, comb(2*p - 1, p - 1))
    composition_checks(p, h12, h13, h112)
    for k in range(1, p):
        equal('alternating binomial product', (-1)**k * comb(n, k),
              prod(1 - F(p, j) for j in range(1, k + 1)))
    for j in range(1, n + 1):
        congruent('finite-field elementary coefficient', elementary(n, j),
                  -1 if j == n else 0, p)
    congruent('reversal for H1', 2*h1, -p*h2 - p**2*h3 - p**3*h4, p**4)
    congruent('reversal for H3', 2*h3, -3*p*h4, p**2)
    equal('Newton e2', 2*e2, h1**2 - h2)
    equal('Newton e3', 6*e3, h1**3 - 3*h1*h2 + 2*h3)
    equal('H22 stuffle', 2*h22, h2**2 - h4)
    equal('H13 stuffle', h13 + harmonic(n, (3, 1)), h1*h3 - h4)
    congruent('H13 reversal', h13, harmonic(n, (3, 1)), p)
    congruent('parity subtraction', plus - minus, 2*p*h1 + 2*p**3*e3, p**5)
    if p >= 7:
        for label, value, modulus in (
                ('H1', h1, p**2), ('H2', h2, p), ('H3', h3, p**2), ('H4', h4, p),
                ('e3', e3, p**2), ('e4', e4, p), ('H13', h13, p), ('H22', h22, p),
                ('H112', h112, p)):
            congruent(label, value, 0, modulus)
        congruent('H2 in terms of H1', p*h2, -2*h1, p**4)
        congruent('H12 in terms of H1', p**2*h12, -3*h1, p**4)
        congruent('plus product evaluation', plus, 1 + 2*p*h1, p**5)

    defects = []
    for name, s, shift, (z, z1, z2), w in ROWS:
        beta = s - 2
        gamma = 1 - 2*s + comb(s, 2)
        g1 = z + z1 + z2
        a, b = F(1), F(0)
        for i in range(1, p):
            x = F(p, i)
            prefix = (1 + beta*p*harmonic(i - 1, (1,))
                      + p**2*(gamma*harmonic(i - 1, (2,)) + beta**2*elementary(i - 1, 2)))
            congruent('prefix through degree two', a, prefix, p**3)
            b += a*x*x*(z + z1*x + z2*x*x)
            a *= (1 - x)**2 * (1 + x)**s
        defect = apery(p + shift, s) - apery(1 + shift, s)
        defects.append(defect % p**5)
        equal(name + ' identity (1)', (a - 1)*g1 + b, defect)
        equal(name + ' diagonal product', a, minus**2 * plus**s)
        quartic = z2*h4 + beta*z1*h13 + gamma*z*h22 + beta**2*z*h112
        cubic = z1*h3 + beta*z*h12
        congruent(name + ' b through degree four', b,
                  p**2*z*h2 + p**3*cubic + p**4*quartic, p**5)
        equal(name + ' coefficient', 2*s*g1 - (2 + 3*beta)*z, -2*w)
        if p >= 7:
            congruent(name + ' diagonal approximation', a - 1, 2*s*p*h1, p**5)
            congruent(name + ' off-diagonal approximation', b, -(2 + 3*beta)*z*p*h1, p**5)
            congruent(name + ' defect', defect, -2*p*h1*w, p**5)
        else:
            expected_ab = {'A': (251, 2375), 'shifted A': (251, 1750),
                           'B': (126, 1625), 'shifted B': (126, 1375)}
            equal(name + ' exceptional matrix entries',
                  (residue(a, p**5), residue(b, p**5)), expected_ab[name])
            congruent(name + ' exceptional scalar', defect, 1750*w, p**5)
    if p == 5:
        equal('fourth inverse-power sum at p=5', residue(h4, p), 4)
        equal('ordinary harmonic number at p=5', h1, F(25, 12))
        equal('scalar predicted by proposed uniform formula', residue(-2*p*h1, p**5), 500)
        equal('exceptional defect vector', defects, [250, 1750, 1875, 1250])
        equal('predicted defect vector', [residue(-2*p*h1*row[-1], p**5) for row in ROWS],
              [2750, 500, 1875, 1250])
    result = ('exception confirmed: actual scalar 1750, proposed scalar 500 (mod 3125)'
              if p == 5 else 'all intermediate checks and four coordinates passed')
    print(f'p={p}: {result}')


if __name__ == '__main__':
    for candidate in range(5, 51):
        if all(candidate % k != 0 for k in range(2, isqrt(candidate) + 1)):
            check(candidate)
