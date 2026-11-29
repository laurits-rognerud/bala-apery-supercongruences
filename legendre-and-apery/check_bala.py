"""Check the congruences directly from the original Legendre generating function."""
from functools import lru_cache
from math import comb


@lru_cache(maxsize=1024)
def row(r, n, modulus):
    # P_n((1+x)/(1-x)) = (1-x)^(-n) sum_i binom(n,i)^2 x^i.
    # Evaluate its rth power by truncated polynomial multiplication.
    def multiply(a, b):
        result = [0] * (n + 1)
        for i, left in enumerate(a):
            if left:
                for j in range(min(len(b), n - i + 1)):
                    result[i + j] += left * b[j]
        return [x % modulus for x in result]
    power = [comb(n, i) ** 2 % modulus for i in range(n + 1)]
    if r < 0:
        inverse = [1]
        for degree in range(1, n + 1):
            inverse.append(-sum(power[j] * inverse[degree-j]
                                for j in range(1, degree+1)) % modulus)
        power = inverse
    acc = [1]
    e = abs(r)
    while e:
        if e % 2:
            acc = multiply(acc, power)
        e //= 2
        if e:
            power = multiply(power, power)
    def weight(m):
        if n*r >= 0:
            return comb(n*r + m, m)
        return (-1)**m * comb(-n*r-1, m)

    return sum(c * weight(n-j) for j, c in enumerate(acc)) % modulus


def valuation(r, p):
    t = 0
    while r % p == 0:
        t += 1
        r //= p
    return t


def main():
    checks = 0
    for p in [5, 7, 11, 13, 17, 19, 23]:
        for k in range(1, 5):
            q = p**k
            if q > 180:
                break
            magnitudes = {1, 2, 3, 4, p, p+1, p*p, q, q-1, q+1}
            for r in sorted(magnitudes | {-r for r in magnitudes}):
                modulus = p**(3+valuation(r, p))
                for n, answer in [(q, 1+2*r), (q-1, 1), (q-q//p, 1)]:
                    assert row(r, n, modulus) == answer % modulus, (p, k, r, n)
                    checks += 1
    for k in range(1, 6):
        q = 3**k
        modulus = 27*q
        for r in [q, -q]:
            assert row(r, q-1, modulus) == 1
            assert row(r, q, modulus) == (1+11*r) % modulus
            checks += 2
    assert row(3, 3, 10**6) == 5623
    diagonal_checks = checks
    for p in [2, 3, 5, 7, 11, 13, 17, 19]:
        loss = valuation(12, p)
        for level in range(1, 7):
            q = p**level
            if q > 200:
                break
            for multiplier in [1, 2, 3, 5, 11]:
                n = multiplier*q
                if n > 220:
                    continue
                # Include row multiples of p and p^2 and both signs.
                magnitudes = {1, 2, 3, p, p*p, 2*p*p, p+2}
                for r in sorted(magnitudes | {-r for r in magnitudes}):
                    mod = p**(3*level + valuation(r, p) - loss)
                    for d in (0, 1):
                        larger = row(r, n-d, mod)
                        smaller = row(r, n//p-d, mod)
                        assert larger == smaller, (p, level, multiplier, r, d)
                        checks += 1
    sharpness_checks = 0
    for level in range(2, 8):
        q = 2**level
        magnitudes = (1, 2, 3, 4, 5, 6, 7, 8, 9, 12, 16, 24, 31, 32, 64)
        for r in (*magnitudes, *(-v for v in magnitudes)):
            power = 3*level + valuation(r, 2) - 2
            mod = 2**(power+1)
            for d in (0, 1):
                diff = row(r, q-d, mod) - row(r, q//2-d, mod)
                assert diff % mod == 2**power, (level, r, d)
                sharpness_checks += 1
    print(f"{diagonal_checks} diagonal, {checks-diagonal_checks} row and "
          f"{sharpness_checks} exact binary valuation tests passed.")
    print("D(3) = 5623 has residue 34 modulo 81.")


if __name__ == "__main__":
    main()
