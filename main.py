#!/usr/bin/env python3
"""Sigma(X) for up to 128 integers < 2^62: small-prime trial division,
deterministic Miller-Rabin, Brent Pollard-rho. Reads /input/<id>.in,
writes /output/<id>.out; falls back to stdin/stdout locally."""
import os, sys
from math import gcd

# primes to 1000 by sieve
_s = bytearray(b"\x01") * 1000
PRIMES = []
for _i in range(2, 1000):
    if _s[_i]:
        PRIMES.append(_i)
        _s[_i*_i:1000:_i] = b"\x00" * len(range(_i*_i, 1000, _i))

def is_prime(n):
    if n < 2: return False
    for p in (2,3,5,7,11,13,17,19,23,29,31,37):
        if n % p == 0: return n == p
    d, r = n - 1, 0
    while d % 2 == 0: d //= 2; r += 1
    # deterministic for n < 3.3e24 with first 13 prime bases
    for a in (2,3,5,7,11,13,17,19,23,29,31,37,41):
        if a % n == 0: continue
        x = pow(a, d, n)
        if x == 1 or x == n - 1: continue
        for _ in range(r - 1):
            x = x * x % n
            if x == n - 1: break
        else:
            return False
    return True

def rho(n):
    if n % 2 == 0: return 2
    if n % 3 == 0: return 3
    c = 1
    while True:
        y, r, q, g = 2, 1, 1, 1
        while g == 1:
            x = y
            for _ in range(r): y = (y*y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                for _ in range(min(256, r - k)):
                    y = (y*y + c) % n
                    q = q * abs(x - y) % n
                g = gcd(q, n); k += 256
            r <<= 1
        if g == n:
            g = 1
            while g == 1:
                ys = (ys*ys + c) % n
                g = gcd(abs(x - ys), n)
        if g != n: return g
        c += 1

def factor(n, out):
    if n == 1: return
    if is_prime(n): out.append(n); return
    d = rho(n)
    factor(d, out); factor(n // d, out)

_cache = {}
def sigma(n):
    v = _cache.get(n)
    if v is not None: return v
    orig, fac = n, {}
    for p in PRIMES:
        if p * p > n: break
        if n % p == 0:
            e = 0
            while n % p == 0: n //= p; e += 1
            fac[p] = e
        if n == 1: break
    if n > 1:
        rest = []
        factor(n, rest)
        for p in rest: fac[p] = fac.get(p, 0) + 1
    ans = 1
    for p, e in fac.items():
        ans *= (pow(p, e + 1) - 1) // (p - 1)
    _cache[orig] = ans
    return ans

def main():
    inp, outp = None, None
    try:
        names = [f for f in os.listdir("/input") if f.endswith(".in")]
    except OSError:
        names = []
    if names:
        inp = "/input/" + names[0]
        outp = "/output/" + names[0][:-3] + ".out"
        data = open(inp, "rb").read()
    else:
        data = sys.stdin.buffer.read()
    nums = list(map(int, data.split()))
    if not nums: return
    xs = nums[1:1 + nums[0]]
    text = "\n".join(str(sigma(x)) for x in xs) + "\n"
    if outp:
        os.makedirs("/output", exist_ok=True)
        open(outp, "w").write(text)
    else:
        sys.stdout.write(text)

if __name__ == "__main__":
    main()
