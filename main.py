#!/usr/bin/env python3
"""Fast prime factorization for batches of integers below 2^62.

Strategy:
  * strip small prime factors with one gcd against the primorial of the
    primes below 1000 (a single C-level gcd replaces 168 trial divisions),
  * decide primality with the deterministic seven-base Miller-Rabin test
    that is exact for every integer below 2^64,
  * split remaining composites with Pollard's rho using Brent cycle
    search and batched gcd (one gcd per 128 steps),
  * cheap exact shortcuts first: perfect squares via isqrt and a short
    Fermat search for factors that lie very close together.

Input:  /input/<id>.in  (the only file there) -- line 1 is N, then N
        integers.  When no such file exists, read the same format from
        standard input instead (the public sample mode).
Output: /output/<id>.out, or standard output in sample mode.  One line
        per input integer: its prime factors in non-decreasing order,
        separated by single spaces.
"""

import os
import sys
from math import gcd, isqrt

# Primes below 1000, built by a tiny sieve at import time.
def _small_primes(limit=1000):
    sieve = bytearray(b"\x01") * limit
    sieve[0:2] = b"\x00\x00"
    for i in range(2, isqrt(limit) + 1):
        if sieve[i]:
            sieve[i * i :: i] = b"\x00" * len(sieve[i * i :: i])
    return [i for i, v in enumerate(sieve) if v]


_SMALL = _small_primes()
_PRIMORIAL = 1
for _p in _SMALL:
    _PRIMORIAL *= _p

# Deterministic Miller-Rabin bases for n < 2^64.
_MR_BASES = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)


def is_prime(n):
    """Exact primality for n < 2^64 (seven-base Miller-Rabin)."""
    if n < 2:
        return False
    for p in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n % p == 0:
            return n == p
    return _mr(n)


def _mr(n):
    """Seven-base Miller-Rabin; caller guarantees n is odd and > 37."""
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    for a in _MR_BASES:
        a %= n
        if a == 0:
            continue
        x = pow(a, d, n)
        if x == 1 or x == n - 1:
            continue
        for _ in range(s - 1):
            x = (x * x) % n
            if x == n - 1:
                break
        else:
            return False
    return True


def _brent(n):
    """Return a nontrivial factor of composite n (Pollard-Brent rho)."""
    if n % 2 == 0:
        return 2
    if n % 3 == 0:
        return 3
    c = 1
    while True:
        y = 2
        r = 1
        q = 1
        g = 1
        x = ys = 0
        while g == 1:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                step = r - k
                if step > 128:
                    step = 128
                for _ in range(step):
                    y = (y * y + c) % n
                    q = (q * (x - y)) % n
                g = gcd(q, n)
                k += step
            r <<= 1
        if g == n:
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd(x - ys, n)
        if g != n:
            return g
        c += 1


def _split(n, out):
    """Append the prime factors of n (>1, no factor below 1000) to out."""
    if n == 1:
        return
    if n < 1000000:
        # Below 1000^2 trial division by the small primes finishes it
        # (a Fermat factor can still carry small prime factors).
        for p in _SMALL:
            if p * p > n:
                break
            while n % p == 0:
                out.append(p)
                n //= p
        if n > 1:
            out.append(n)
        return
    if n % 2 == 0:
        out.append(2)
        _split(n // 2, out)
        return
    root = isqrt(n)
    if root * root == n:
        _split(root, out)
        _split(root, out)
        return
    if _mr(n):
        out.append(n)
        return
    # Short Fermat search: catches factor pairs that lie close together
    # (for example 1000000007 * 1000000009) almost instantly.
    a = root + 1
    for _ in range(24):
        b2 = a * a - n
        b = isqrt(b2)
        if b * b == b2 and a > b:
            _split(a - b, out)
            _split(a + b, out)
            return
        a += 1
    d = _brent(n)
    _split(d, out)
    _split(n // d, out)


def factor(n):
    """Return the sorted list of prime factors of n."""
    out = []
    # g holds each distinct small prime factor of n exactly once; walk
    # the small primes only until every one of them has been extracted.
    g = gcd(n, _PRIMORIAL)
    if g > 1:
        for p in _SMALL:
            if g % p == 0:
                while n % p == 0:
                    out.append(p)
                    n //= p
                g //= p
                if g == 1:
                    break
    if n > 1:
        _split(n, out)
    out.sort()
    return out


def solve(data):
    nums = list(map(int, data.split()))
    if not nums:
        return ""
    count = nums[0]
    values = nums[1 : 1 + count]
    cache = {}
    lines = []
    for value in values:
        line = cache.get(value)
        if line is None:
            line = " ".join(map(str, factor(value)))
            cache[value] = line
        lines.append(line)
    return "\n".join(lines) + "\n"


def main():
    in_dir = "/input"
    name = None
    try:
        for entry in sorted(os.listdir(in_dir)):
            if entry.endswith(".in"):
                name = entry
                break
    except OSError:
        name = None
    if name is not None:
        with open(os.path.join(in_dir, name), "rb") as fh:
            data = fh.read()
        result = solve(data)
        os.makedirs("/output", exist_ok=True)
        out_name = name[:-3] + ".out"
        with open(os.path.join("/output", out_name), "w") as fh:
            fh.write(result)
    else:
        data = sys.stdin.buffer.read()
        sys.stdout.write(solve(data))


if __name__ == "__main__":
    main()
