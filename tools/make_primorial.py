# SPDX-License-Identifier: MIT
"""Regenerate primorial.bin: the product of every prime up to 50,000,
stored as big-endian bytes.  Run from anywhere:

    python3 tools/make_primorial.py
"""

import os
from math import isqrt, prod

LIMIT = 50000


def main():
    sieve = bytearray(b"\x01") * (LIMIT + 1)
    sieve[0:2] = b"\x00\x00"
    for i in range(2, isqrt(LIMIT) + 1):
        if sieve[i]:
            sieve[i * i :: i] = b"\x00" * ((LIMIT - i * i) // i + 1)
    primorial = prod(i for i in range(2, LIMIT + 1) if sieve[i])
    path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "primorial.bin")
    with open(path, "wb") as fh:
        fh.write(primorial.to_bytes((primorial.bit_length() + 7) // 8, "big"))
    print(f"wrote {path}: {primorial.bit_length()} bits")


if __name__ == "__main__":
    main()
