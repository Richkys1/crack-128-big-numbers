# SPDX-License-Identifier: MIT
"""Factor up to 128 integers below 2**62, as fast as pure Python allows.

Strategy
--------
1. Batch small-factor extraction.  The primorial -- the product of
   every prime up to 50,000 -- is generated in source at startup by
   sieving and multiplying the primes in a product tree.  One gcd of
   that primorial against the product of the whole batch reveals every
   prime <= 50,000 that divides any input; a second gcd per number then
   isolates that number's small prime factors.  This replaces trial
   division by thousands of primes with a handful of C-level gcds.
2. Whatever is left over has no prime factor <= 50,000, so a leftover
   below 50,000**2 is certainly prime, and a leftover square is split
   instantly with ``math.isqrt`` instead of Pollard's rho.
3. Larger leftovers get a deterministic Miller-Rabin test (the seven
   bases known to decide every integer below 2**64, with cheaper
   proven base sets for smaller ranges), and composites are split with
   Pollard's rho using Brent's cycle search and batched gcds.

Everything is deterministic: the same input always produces the same
output bytes.
"""

import os
from math import gcd, isqrt

LIMIT = 50000
LIMIT_SQ = LIMIT * LIMIT
SMALL_PRIMES = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47)
# Deterministic Miller-Rabin bases (Jim Sinclair's set, valid < 2**64).
MR_BASES = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)
# First-prime base sets, valid below the stated bounds.
MR_SMALL = (2, 3, 5, 7, 11)          # < 2,152,302,898,747
MR_SMALL_BOUND = 2152302898747
MR_MID = (2, 3, 5, 7, 11, 13)        # < 3,474,749,660,383
MR_MID_BOUND = 3474749660383

_sieve = None


def small_sieve():
    """bytearray where index i is 1 iff i is prime, for i <= LIMIT."""
    global _sieve
    if _sieve is None:
        s = bytearray(b"\x01") * (LIMIT + 1)
        s[0:2] = b"\x00\x00"
        for i in range(2, isqrt(LIMIT) + 1):
            if s[i]:
                s[i * i :: i] = b"\x00" * ((LIMIT - i * i) // i + 1)
        _sieve = s
    return _sieve


def make_primorial():
    """Product of every prime <= LIMIT, built in source (no data file).

    A product tree keeps the intermediate multiplications balanced, so
    building the ~72k-bit primorial costs only a few milliseconds.
    """
    sieve = small_sieve()
    level = [i for i in range(2, LIMIT + 1) if sieve[i]]
    while len(level) > 1:
        nxt = [level[i] * level[i + 1] for i in range(0, len(level) - 1, 2)]
        if len(level) & 1:
            nxt.append(level[-1])
        level = nxt
    return level[0]


def is_prime(n):
    """Deterministic primality for n < 2**64 (n odd, no small factors)."""
    if n < MR_SMALL_BOUND:
        bases = MR_SMALL
    elif n < MR_MID_BOUND:
        bases = MR_MID
    else:
        bases = MR_BASES
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    for a in bases:
        a %= n
        if a == 0:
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
    """Return a proper factor of composite n (Brent's rho, batched gcd)."""
    c = 1
    while True:
        y = 2
        r = 1
        g = 1
        x = ys = 0
        while g == 1:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r:
                ys = y
                q = 1
                lim = r - k
                if lim > 64:
                    lim = 64
                for _ in range(lim):
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                g = gcd(q, n)
                if g != 1:
                    break
                k += 64
            r <<= 1
            if r > 1 << 23:  # unlucky polynomial; try the next one
                break
        if g == n:
            # The batch caught both factors at once; walk it again
            # step by step to separate them.
            g = 1
            steps = 0
            while g == 1 and steps <= 64:
                ys = (ys * ys + c) % n
                g = gcd(x - ys, n)
                steps += 1
        if 1 < g < n:
            return g
        c += 1


def factor_rest(n, out):
    """Append prime factors of n to out.

    Invariant: n has no prime factor <= LIMIT.
    """
    if n == 1:
        return
    if n < LIMIT_SQ:
        out.append(n)
        return
    r = isqrt(n)
    if r * r == n:
        start = len(out)
        factor_rest(r, out)
        out.extend(out[start:])
        return
    if is_prime(n):
        out.append(n)
        return
    d = pollard(n)
    factor_rest(d, out)
    factor_rest(n // d, out)


def split_small(g, out):
    """Append the distinct prime factors of g to out.

    g is a product of distinct primes, each <= LIMIT.
    """
    if g == 1:
        return
    for p in SMALL_PRIMES:
        if g == 1:
            return
        if g % p == 0:
            out.append(p)
            g //= p
    if g == 1:
        return
    if g <= LIMIT and small_sieve()[g]:
        out.append(g)
        return
    # g is composite here: a prime leftover would be <= LIMIT and the
    # sieve above would have caught it.
    d = pollard(g)
    split_small(d, out)
    split_small(g // d, out)


def factor_one(n, small_gcd):
    """Prime factors of n, given gcd(n, primorial) as small_gcd."""
    factors = []
    rem = n
    if small_gcd > 1:
        primes = []
        split_small(small_gcd, primes)
        primes.sort()
        for p in primes:
            if p == 2:
                e = (rem & -rem).bit_length() - 1
                if e:
                    factors.extend([2] * e)
                    rem >>= e
            else:
                while rem % p == 0:
                    factors.append(p)
                    rem //= p
    factor_rest(rem, factors)
    factors.sort()
    return factors


def main():
    names = os.listdir("/input")
    name = names[0]
    with open(os.path.join("/input", name), "rb") as fh:
        data = fh.read().split()
    nums = [int(tok) for tok in data[1:]]
    # The first token is N; trust the tokens that follow it.
    nums = nums[: int(data[0])]

    primorial = make_primorial()

    if len(nums) >= 16:
        # One big gcd for the whole batch, then a cheap gcd per number.
        prod = 1
        for x in nums:
            prod *= x
        batch = gcd(prod, primorial)
        small_gcds = [gcd(x, batch) for x in nums]
    else:
        small_gcds = [gcd(x, primorial) for x in nums]

    cache = {}
    lines = []
    for x, g in zip(nums, small_gcds):
        fac = cache.get(x)
        if fac is None:
            fac = factor_one(x, g)
            cache[x] = fac
        lines.append(" ".join(map(str, fac)))

    out_name = name[:-3] + ".out" if name.endswith(".in") else name + ".out"
    with open(os.path.join("/output", out_name), "w") as fh:
        fh.write("\n".join(lines))
        fh.write("\n")


if __name__ == "__main__":
    main()
