#!/usr/bin/env python3
"""Sum of divisors sigma(X) for up to 128 integers X < 2**62.

Strategy
--------
1. Strip small prime factors (primes <= 100) by trial division.
2. Deterministic Miller-Rabin for < 2**64 recognises prime remainders
   (sigma contribution is then trivial).
3. Perfect squares are reduced to their root.
4. Remaining hard composites first get a short rho pass and a Pollard
   p-1 stage (pow() in C), then a batch Pollard-Brent rho:
   several numbers are packed into one modulus M = product of the group
   (CRT packing), so a single rho sequence modulo M evolves modulo every
   prime factor of every group member at once.  Differences against the
   Brent anchor are accumulated into a product q and one gcd(q, M) per
   sub-batch (in C) reveals any collision.  When a member splits, it is
   removed from M and the sequence is reduced modulo the smaller M.
   Splitting repeats until every factor is prime, then sigma is built
   multiplicatively from the prime factorisation.

Pure standard library only.
"""

import os
import sys
from functools import lru_cache
from math import gcd, isqrt, prod

SMALL_PRIMES = (
    2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61,
    67, 71, 73, 79, 83, 89, 97,
)

# Deterministic Miller-Rabin bases for n < 2**64.
_MR_BASES = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)

GROUP_SIZE = 4         # numbers packed into one CRT modulus
SUB_BATCH = 128        # rho steps between gcd checks


@lru_cache(maxsize=None)
def is_prime(n):
    """Deterministic primality test for n < 2**64.

    Cached: square reduction and split halves revisit the same piece
    often, and a cached verdict is far cheaper than Miller-Rabin.
    """
    if n < 2:
        return False
    for p in SMALL_PRIMES:
        if n % p == 0:
            return n == p
    d = n - 1
    s = (d & -d).bit_length() - 1  # exponent of 2 in n - 1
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


def _batch_split(ns, max_block=None):
    """Split composites in ns; return {index: proper divisor}.

    All ns must be composite.  Runs Brent's rho on the product modulus:
    each block first advances r steps unchecked (cheap), then checks the
    next r steps against the block anchor with a batched gcd.  With
    max_block set, stops after that block size and may return a partial
    result (a quick pass for numbers with a smallish factor).
    """
    splits = {}
    remaining = list(range(len(ns)))
    c = 1
    attempts = 0
    limit = max_block if max_block is not None else (1 << 18)
    while remaining:
        attempts += 1
        if attempts > 8:
            # Extremely defensive fallback: split one by one.
            for i in remaining:
                splits[i] = _pollard_brent_single(ns[i])
            break
        modulus = prod(ns[i] for i in remaining)
        x = 2 % modulus
        block = 1
        while remaining and block <= limit:
            y = x  # Brent anchor for this block
            for _ in range(block):
                x = (x * x + c) % modulus
            done = 0
            while done < block and remaining:
                steps = SUB_BATCH if block - done > SUB_BATCH else block - done
                x_start = x
                q = 1
                for _ in range(steps):
                    x = (x * x + c) % modulus
                    q = (q * (x - y)) % modulus
                done += steps
                if gcd(q, modulus) == 1:
                    continue
                # A collision happened inside this sub-batch: replay it
                # step by step and harvest every split it contains.
                xb = x_start
                for _ in range(steps):
                    xb = (xb * xb + c) % modulus
                    g = gcd(xb - y, modulus)
                    if g == 1:
                        continue
                    still = []
                    for i in remaining:
                        d = gcd(g, ns[i])
                        if 1 < d < ns[i]:
                            splits[i] = d
                        else:
                            still.append(i)
                    if len(still) == len(remaining):
                        continue
                    remaining = still
                    if not remaining:
                        break
                    # Project the sequence onto the smaller modulus.
                    modulus = prod(ns[i] for i in remaining)
                    x %= modulus
                    y %= modulus
                    xb %= modulus
            block <<= 1
        if max_block is not None:
            break
        c += 1  # restart the still-unsplit remainder with a new polynomial
    return splits


def _pm1_chunk_exponents():
    """Pollard p-1 stage-1 exponents for B = 5000, in three chunks.

    Chunk k holds the prime powers p**e <= 5000 for primes p in the
    k-th range, so gcd checks between chunks can harvest splits early
    and shrink the modulus before the expensive later chunks.
    """
    bound = 5000
    sieve = bytearray(b"\x01") * (bound + 1)
    sieve[0:2] = b"\x00\x00"
    for i in range(2, isqrt(bound) + 1):
        if sieve[i]:
            sieve[i * i::i] = b"\x00" * len(range(i * i, bound + 1, i))
    chunks = [[], [], []]
    for p in range(2, bound + 1):
        if not sieve[p]:
            continue
        pe = p
        while pe * p <= bound:
            pe *= p
        chunks[0 if p <= 500 else 1 if p <= 2000 else 2].append(pe)
    return tuple(prod(chunk) for chunk in chunks)


_PM1_CHUNKS = _pm1_chunk_exponents()


def _p_minus_1_splits(ns):
    """Pollard p-1 (B = 5000) on the product modulus of ns.

    pow() runs in C, so this cheaply splits every member that has a
    prime factor p with p - 1 5000-smooth.  Returns {index: divisor}
    for the members it manages to split; the rest are left for rho.
    """
    splits = {}
    remaining = list(range(len(ns)))
    modulus = prod(ns)
    a = 2
    for exponent in _PM1_CHUNKS:
        if not remaining:
            break
        a = pow(a, exponent, modulus)
        if a == 1:
            break  # every factor already divides a - 1; nothing to gain
        g = gcd(a - 1, modulus)
        if g == 1:
            continue
        still = []
        for i in remaining:
            d = gcd(g, ns[i])
            if 1 < d < ns[i]:
                splits[i] = d
            else:
                still.append(i)
        if len(still) < len(remaining):
            remaining = still
            if remaining:
                modulus = prod(ns[i] for i in remaining)
                a %= modulus
    return splits


def _pollard_brent_single(n):
    """Plain Pollard-Brent for one composite n; returns a proper divisor."""
    if n % 2 == 0:
        return 2
    c = 1
    while True:
        y = 2
        r = 1
        g = 1
        while g == 1:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            q = 1
            while k < r and g == 1:
                ys = y
                for _ in range(min(SUB_BATCH, r - k)):
                    y = (y * y + c) % n
                    q = (q * abs(x - y)) % n
                g = gcd(q, n)
                k += SUB_BATCH
            r <<= 1
            if r > (1 << 20):
                break
        if g == n:
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd(abs(x - ys), n)
        if 1 < g < n:
            return g
        c += 1


def sigma_all(values):
    """Return [sigma(v) for v in values].

    Duplicate inputs are factored once and their sigma is reused from a
    per-value cache, so a batch full of repeats costs no extra work.
    Values <= 1 need no factoring at all: sigma(1) = 1, and 0 (outside
    the stated input range) maps to 0 instead of looping forever in
    the square-reduction step below.
    """
    # Deduplicate while remembering positions.
    uniq = list(dict.fromkeys(values))
    factors = {v: {} for v in uniq}  # value -> {prime: exponent}
    # Work stack of (root value, piece still to factor, small primes done?)
    stack = [(v, v, False) for v in uniq if v > 1]
    while stack:
        hard = []  # (root, piece) needing rho
        while stack:
            root, n, stripped = stack.pop()
            if n == 1:
                continue
            fac = factors[root]
            if not stripped:
                for p in SMALL_PRIMES:
                    if p * p > n:
                        break
                    if n % p == 0:
                        e = 0
                        while n % p == 0:
                            n //= p
                            e += 1
                        fac[p] = fac.get(p, 0) + e
                        if n == 1:
                            break
                if n == 1:
                    continue
            if is_prime(n):
                fac[n] = fac.get(n, 0) + 1
                continue
            r = isqrt(n)
            if r * r == n:
                stack.append((root, r, stripped))
                stack.append((root, r, stripped))
                continue
            hard.append((root, n))
        if not hard:
            break
        # Split hard composites in CRT-packed groups, cheapest first:
        # a short rho pass catches smallish factors, Pollard p-1 (C
        # pow) catches smooth p - 1, full rho finishes the rest.
        def harvest(items, splits):
            rest = []
            for idx, (root, n) in enumerate(items):
                d = splits.get(idx)
                if d is None:
                    rest.append((root, n))
                else:
                    stack.append((root, d, True))
                    stack.append((root, n // d, True))
            return rest

        def grouped(items, fn):
            rest = []
            for start in range(0, len(items), GROUP_SIZE):
                group = items[start:start + GROUP_SIZE]
                rest.extend(harvest(group, fn([n for _, n in group])))
            return rest

        hard = grouped(hard, lambda ns: _batch_split(ns, max_block=256))
        if len(hard) >= 8:
            hard = grouped(hard, _p_minus_1_splits)
        if hard:
            grouped(hard, _batch_split)
    # Assemble sigma once per distinct value, then replay from cache.
    sigma_by_value = {}
    for v in uniq:
        if v <= 0:
            sigma_by_value[v] = 0
            continue
        total = 1
        for p, e in factors[v].items():
            # 1 + p + ... + p**e
            total *= (pow(p, e + 1) - 1) // (p - 1)
        sigma_by_value[v] = total
    return [sigma_by_value[v] for v in values]


def solve_text(text):
    nums = [int(tok) for tok in text.split()]
    if not nums:
        return ""
    n = nums[0]
    vals = nums[1:1 + n] if len(nums) > 1 else []
    if len(vals) < n:  # tolerate a truncated / headerless input
        vals = nums[1:] if len(nums) > 1 else nums
    return "\n".join(str(s) for s in sigma_all(vals)) + "\n"


def main():
    in_dir = "/input"
    files = []
    if os.path.isdir(in_dir):
        files = sorted(f for f in os.listdir(in_dir) if f.endswith(".in"))
    if files:
        os.makedirs("/output", exist_ok=True)
        for name in files:
            with open(os.path.join(in_dir, name), "r") as fh:
                result = solve_text(fh.read())
            out_name = name[:-3] + ".out"
            with open(os.path.join("/output", out_name), "w") as fh:
                fh.write(result)
    else:
        sys.stdout.write(solve_text(sys.stdin.read()))


if __name__ == "__main__":
    main()
