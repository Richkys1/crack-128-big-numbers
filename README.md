# Crack 128 Big Numbers

[![make.fun bounty](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb?ref=xmc7n7gx)
[![rank](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/Richkys1/crack-128-big-numbers/rank.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb?ref=xmc7n7gx)
[![reward](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/Richkys1/crack-128-big-numbers/reward.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb?ref=xmc7n7gx)

Factor up to 128 integers below 2^62 into primes, in pure Python, as fast
as I could make it. `main.py` reads the one file in `/input` and writes
one line of prime factors per number to `/output`.

## How it works

Trial-dividing 128 numbers by thousands of primes in a Python loop is
slow, so the small factors come out in bulk instead:

1. The primorial — the product of every prime up to 50,000 — is
   generated in source at startup (sieve plus a product tree; no data
   file ships with the entry). One gcd of that primorial
   against the product of the whole batch finds every prime ≤ 50,000
   that divides any input; one more gcd per number isolates its own
   small factors. A few C-level gcds replace thousands of Python-level
   divisions.
2. A leftover with no prime factor ≤ 50,000 is prime on sight if it is
   below 50,000², and a leftover square splits instantly with
   `math.isqrt` rather than going through Pollard's rho.
3. Bigger leftovers get a deterministic Miller–Rabin test — the seven
   bases known to decide every integer below 2^64, with cheaper proven
   base sets for smaller ranges — and composites are split with
   Pollard's rho (Brent's cycle search, gcd batched every 64 steps).

Repeated inputs are factored once and cached. Everything is
deterministic, so two runs write identical bytes.

## Checking it

All four public examples from the bounty kit reproduce byte for byte.
I also fuzzed it against numbers built from known primes (prime powers,
products of two primes near 2^31, strong pseudoprimes like
3825123056546413051, Carmichael numbers, 2^62 − 1, duplicates, and
everything from 2 to 1999) — 2,891 cases, every factorization exact.

Bounty: https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb?ref=xmc7n7gx
Referral code: `xmc7n7gx`

## License

MIT — see [LICENSE](LICENSE).
