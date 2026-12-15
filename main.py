"""sigma(X), sum of positive divisors, for up to 128 integers < 2^62.

Trial division by primes below 1000, deterministic Miller-Rabin for
n < 2^64, a perfect-square shortcut, and Pollard-Brent rho (gcd every
128 steps, restart with the next constant on failure). Reads the .in
file in MAKEFUN_INPUT_DIR (default /input), writes the matching .out
file in MAKEFUN_OUTPUT_DIR (default /output).
"""

import os
from math import gcd, isqrt

_sieve = bytearray(b"\x01") * 1000
for _i in range(2, 32):
    if _sieve[_i]:
        _sieve[_i * _i:1000:_i] = b"\x00" * len(range(_i * _i, 1000, _i))
SMALL_PRIMES = [i for i in range(2, 1000) if _sieve[i]]

# These seven bases decide primality for every n < 2^64.
MR_BASES = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)


def is_prime(n):
    if n < 2:
        return False
    for p in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n % p == 0:
            return n == p
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    for a in MR_BASES:
        if a % n == 0:
            continue
        x = pow(a, d, n)
        if x == 1 or x == n - 1:
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True


def pollard(n):
    """Return a nontrivial factor of composite n (Brent's rho)."""
    if n % 2 == 0:
        return 2
    c = 1
    while True:
        y = c + 1
        r = q = g = 1
        x = ys = y
        while g == 1 and r <= 1 << 20:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                for _ in range(min(128, r - k)):
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                g = gcd(q, n)
                k += 128
            r <<= 1
        if g == n:  # Backtrack through the last batch step by step.
            g = 1
            for _ in range(1000000):
                ys = (ys * ys + c) % n
                g = gcd(x - ys, n)
                if g > 1:
                    break
        if 1 < g < n:
            return g
        c += 1  # This constant failed; restart deterministically.


def factor(n, counts):
    """Add the prime factorization of n into the dict counts."""
    if n == 1:
        return
    if is_prime(n):
        counts[n] = counts.get(n, 0) + 1
        return
    root = isqrt(n)
    if root * root == n:
        sub = {}
        factor(root, sub)
        for p, e in sub.items():
            counts[p] = counts.get(p, 0) + 2 * e
        return
    d = pollard(n)
    factor(d, counts)
    factor(n // d, counts)


def sigma(x):
    counts = {}
    m = x
    for p in SMALL_PRIMES:
        if p * p > m:
            break
        if m % p == 0:
            e = 0
            while m % p == 0:
                m //= p
                e += 1
            counts[p] = e
            if m == 1:
                break
    if m > 1:
        factor(m, counts)
    result = 1
    for p, e in counts.items():
        result *= (pow(p, e + 1) - 1) // (p - 1)
    return result


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    os.makedirs(out_dir, exist_ok=True)
    for name in sorted(os.listdir(in_dir)):
        if not name.endswith(".in"):
            continue
        with open(os.path.join(in_dir, name), "rb") as f:
            data = list(map(int, f.read().split()))
        cache = {}
        answers = []
        for x in data[1:1 + data[0]]:
            if x not in cache:
                cache[x] = sigma(x)
            answers.append(str(cache[x]))
        with open(os.path.join(out_dir, name[:-3] + ".out"), "w") as f:
            f.write("\n".join(answers) + "\n")


if __name__ == "__main__":
    main()
