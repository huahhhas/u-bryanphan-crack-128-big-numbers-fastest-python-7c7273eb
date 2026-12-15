"""Fastest Python factorer: factor up to 128 integers below 2^62.

Strategy, tuned for the 0.75 s per-case cap (least CPU time wins):
  * strip factors of two by bit tricks;
  * trial division by the odd primes up to 1009, batched as three gcds
    against primorial chunks (C-level gcds instead of 168 Python mods);
    only a chunk whose gcd is nontrivial is scanned prime by prime;
  * perfect-square shortcut (prime squares are common in the mix);
  * Baillie-PSW primality: strong Miller-Rabin base 2 plus a strong
    Lucas test with Selfridge parameters. BPSW is verified correct for
    every n < 2^64, and it beats seven Miller-Rabin powmods here
    because the Lucas ladder is ~62 cheap steps;
  * Pollard's rho with Brent's cycle search and batched gcd (batch 128).
Duplicate inputs are factored once and cached.
"""
import os
import sys
from math import gcd, isqrt

# Odd primes up to 1009 via a tiny sieve, grouped into primorial chunks
# of at most ~512 bits so each gcd stays cheap.
_sieve = bytearray(b'\x01') * 1010
_sieve[0:2] = b'\x00\x00'
for _i in range(2, 32):
    if _sieve[_i]:
        _sieve[_i * _i:: _i] = b'\x00' * len(range(_i * _i, 1010, _i))
CHUNKS = []
_cur_prod = 1
_cur_primes = []
for _p in range(3, 1010):
    if not _sieve[_p]:
        continue
    if _cur_prod.bit_length() + _p.bit_length() > 512:
        CHUNKS.append((_cur_prod, tuple(_cur_primes)))
        _cur_prod = 1
        _cur_primes = []
    _cur_prod *= _p
    _cur_primes.append(_p)
CHUNKS.append((_cur_prod, tuple(_cur_primes)))
del _sieve, _cur_prod, _cur_primes, _i, _p


def _jacobi(a, n):
    a %= n
    r = 1
    while a:
        while a % 2 == 0:
            a //= 2
            if n & 7 in (3, 5):
                r = -r
        a, n = n, a
        if a & 3 == 3 and n & 3 == 3:
            r = -r
        a %= n
    return r if n == 1 else 0


def is_prime(n):
    """Baillie-PSW for odd non-square n > 1009 with no factor <= 1009."""
    # Strong Miller-Rabin, base 2.
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    x = pow(2, d, n)
    if x != 1 and x != n - 1:
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    # Selfridge parameters: D = 5, -7, 9, -11, ... first with
    # jacobi(D, n) = -1. For D = 5, jacobi(5, n) = -1 iff n % 5 in
    # (2, 3) by quadratic reciprocity, so skip the jacobi call there.
    if n % 5 in (2, 3):
        D, Q = 5, -1
    else:
        D = -7
        while True:
            j = _jacobi(D, n)
            if j == -1:
                break
            if j == 0:
                return abs(D) == n
            D = -(D + 2) if D > 0 else -(D - 2)
        Q = (1 - D) // 4
    # Strong Lucas test: n + 1 = d * 2^s with d odd; P = 1.
    d = n + 1
    s = (d & -d).bit_length() - 1
    d >>= s
    # Lucas ladder for (U_d, V_d, Q^d), starting from m = 1.
    U, V, Qk = 1, 1, Q
    for bit in bin(d)[3:]:
        U = U * V % n
        V = (V * V - 2 * Qk) % n
        Qk = Qk * Qk % n
        if bit == '1':
            U, V = U + V, D * U + V
            if U & 1:
                U += n
            if V & 1:
                V += n
            U = (U // 2) % n
            V = (V // 2) % n
            Qk = Qk * Q % n
    if U == 0 or V == 0:
        return True
    for _ in range(s - 1):
        V = (V * V - 2 * Qk) % n
        Qk = Qk * Qk % n
        if V == 0:
            return True
    return False


def rho(n):
    """Return a nontrivial factor of composite odd n (Brent + batch gcd)."""
    c = 1
    while True:
        y = 2
        r = 1
        q = 1
        g = 1
        while g == 1:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                lim = r - k
                if lim > 128:
                    lim = 128
                for _ in range(lim):
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                g = gcd(q, n)
                k += 128
            r <<= 1
        if g == n:
            # Batch overshot: replay it one step at a time.
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd(x - ys, n)
        if g != n:
            return g
        c += 1  # unlucky polynomial; try the next one


def factor_into(n, out):
    """Append prime factors of odd n (no factor <= 1009, n > 1) to out."""
    r = isqrt(n)
    if r * r == n:
        factor_into(r, out)
        factor_into(r, out)
        return
    if is_prime(n):
        out.append(n)
        return
    d = rho(n)
    factor_into(d, out)
    factor_into(n // d, out)


def factor(n):
    out = []
    if n % 2 == 0:
        tz = (n & -n).bit_length() - 1
        out.extend([2] * tz)
        n >>= tz
    if n > 1:
        for prod, primes in CHUNKS:
            if n == 1:
                break
            if gcd(n, prod) > 1:
                for p in primes:
                    if p * p > n:
                        out.append(n)
                        n = 1
                        break
                    while n % p == 0:
                        out.append(p)
                        n //= p
                    if n == 1:
                        break
        if n > 1:
            factor_into(n, out)
    out.sort()
    return out


def main():
    if len(sys.argv) > 2:
        in_path, out_path = sys.argv[1], sys.argv[2]
    else:
        name = [f for f in os.listdir('/input') if f.endswith('.in')][0]
        in_path = '/input/' + name
        out_path = '/output/' + name[:-3] + '.out'
    with open(in_path, 'rb') as fh:
        nums = list(map(int, fh.read().split()))
    cache = {}
    lines = []
    for x in nums[1:1 + nums[0]]:
        line = cache.get(x)
        if line is None:
            line = ' '.join(map(str, factor(x)))
            cache[x] = line
        lines.append(line)
    with open(out_path, 'w') as fh:
        fh.write('\n'.join(lines) + '\n')


if __name__ == '__main__':
    main()
