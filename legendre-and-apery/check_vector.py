"""Check both Apéry numbers and both shifted values from their defining sums."""


def unit_part(a, p):
    count = 0
    while a % p == 0:
        a //= p
        count += 1
    return a, count


def apery(n, p, exponent):
    modulus = p**exponent
    # left = binom(n,i), right = binom(n+i,i), tracked as unit times p-power.
    left = right = 1
    lv = rv = 0
    sum_a = sum_b = 1
    for i in range(1, n + 1):
        a, av = unit_part(n - i + 1, p)
        b, bv = unit_part(n + i, p)
        den, dv = unit_part(i, p)
        inverse = pow(den, -1, modulus)
        left = left * a * inverse % modulus
        right = right * b * inverse % modulus
        lv += av - dv
        rv += bv - dv
        b_exp = 2 * lv + rv
        if b_exp < exponent:
            term = left * left * right * p**b_exp % modulus
            sum_b += term
            sum_a += term * right * p**rv
    return sum_a % modulus, sum_b % modulus


def check(p, r):
    n = p**r
    exp = 3 * r + 3
    mod = p**exp
    harmonic_mod = p**(r + 3)
    s = sum(pow(j, -2, harmonic_mod) for j in range(1, n) if j % p) % harmonic_mod
    common = n*n*s % mod
    differences = []
    for shifted in (0, 1):
        x = apery(n - shifted, p, exp)
        y = apery(n // p - shifted, p, exp)
        differences.extend((a - b) % mod for a, b in zip(x, y))
    # Order here is A, B, A-shift, B-shift, and the coefficients are doubled.
    observed = [(2*v) % mod for v in differences]
    expected = [(c*common) % mod for c in (-14, -5, 2, 5)]
    ok = [a == b for a,b in zip(observed, expected)]
    print(f"p={p}, r={r}: {ok}", flush=True)
    if not all(ok):
        for x,y in zip(expected,observed):
            print("  residual:", (y-x) % mod)
        raise AssertionError("Apéry defect vector did not match the prediction")


if __name__ == "__main__":
    for p, maximum_r in ((5,7),(7,6),(11,4),(13,4),(17,4),(19,3),(23,3),(29,3),(31,3)):
        for r in range(2, maximum_r+1):
            check(p, r)
