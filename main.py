import sys
from math import isqrt
from itertools import accumulate

def build_pi(limit):
    """pi[x] = number of primes <= x, for all x up to limit."""
    sieve = bytearray(b"\x01") * (limit + 1)
    sieve[0:2] = b"\x00\x00"
    for i in range(2, isqrt(limit) + 1):
        if sieve[i]:
            sieve[i * i:limit + 1:i] = b"\x00" * ((limit - i * i) // i + 1)
    return list(accumulate(sieve))

def small_primes(m):
    sieve = bytearray(b"\x01") * (m + 1)
    sieve[0:2] = b"\x00\x00"
    for i in range(2, isqrt(m) + 1):
        if sieve[i]:
            sieve[i * i:m + 1:i] = b"\x00" * ((m - i * i) // i + 1)
    return [i for i, v in enumerate(sieve) if v]

_SMALL_PRIMES = (2, 3, 5, 7, 11, 13)
_phi_counts = None
_phi_per = 0

def build_phi_small():
    global _phi_counts, _phi_per
    period = 30030
    flags = bytearray(b"\x01") * period
    flags[0] = 0
    for p in _SMALL_PRIMES:
        for m in range(0, period, p):
            flags[m] = 0
    counts = [0] * period
    c = 0
    for i in range(period):
        if flags[i]:
            c += 1
        counts[i] = c
    _phi_counts = counts
    _phi_per = c  # phi(30030, 6) == 5760

def phi(x, s, primes, cache):
    if s == 0:
        return x
    if s == 6:
        q, r = divmod(x, 30030)
        return q * _phi_per + _phi_counts[r]
    if s < 6:
        if s == 1:
            return x - (x >> 1)
        p = _SMALL_PRIMES[s - 1]
        return phi(x, s - 1, primes, cache) - phi(x // p, s - 1, primes, cache)
    p = primes[s - 1]
    if p >= x:
        return 1
    key = (x << 7) | s
    v = cache.get(key)
    if v is not None:
        return v
    res = phi(x, s - 1, primes, cache) - phi(x // p, s - 1, primes, cache)
    if x <= 5000000:
        cache[key] = res
    return res

def prime_pi(n):
    if n < 2:
        return 0
    limit = int(n ** 0.75) + 100
    pi = build_pi(limit)
    if n <= limit:
        return pi[n]
    primes = small_primes(isqrt(n))
    build_phi_small()
    r4 = int(round(n ** 0.25))
    while pow(r4 + 1, 4) <= n:
        r4 += 1
    while pow(r4, 4) > n:
        r4 -= 1
    a = pi[r4]
    b = pi[isqrt(n)]
    r3 = int(round(n ** (1.0 / 3.0)))
    while pow(r3 + 1, 3) <= n:
        r3 += 1
    while pow(r3, 3) > n:
        r3 -= 1
    c = pi[r3]
    cache = {}
    total = phi(n, a, primes, cache) + a - 1
    for i in range(a, b):
        w = n // primes[i]
        total -= pi[w] - i
        if i < c:
            bi = pi[isqrt(w)]
            pw = primes
            for j in range(i, bi):
                total -= pi[w // pw[j]] - j
    return total

def main():
    data = sys.stdin.read().split()
    if not data:
        return
    sys.stdout.write(str(prime_pi(int(data[0]))))

if __name__ == "__main__":
    main()
