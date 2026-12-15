"""Fastest-Python factorer for up to 128 integers below 2^62.

Strategy, cheapest first:
  * strip factors of two and every prime factor up to 1000 with one
    gcd against the primorial (the product of those primes);
  * deterministic Miller-Rabin for 64-bit integers (seven bases),
    so primes never reach the expensive stages;
  * a square check and a few Fermat steps for close factor pairs;
  * Brent's Pollard rho in budgeted segments, interleaved with
    Pollard's p-1 method.  The p-1 exponentiations run inside the
    C implementation of pow(), so a stage that catches a factor
    whose p-1 is smooth is far cheaper than the rho iterations it
    replaces; rho resumes from its saved state when p-1 fails.
"""

import os
from itertools import compress
from math import gcd, isqrt, prod


def _sieve(limit):
    """All primes up to limit, via a bytearray sieve."""
    flags = bytearray(b"\x01") * (limit + 1)
    flags[0:2] = b"\x00\x00"
    for i in range(2, isqrt(limit) + 1):
        if flags[i]:
            flags[i * i :: i] = b"\x00" * ((limit - i * i) // i + 1)
    return list(compress(range(limit + 1), flags))


_SMALL = _sieve(1000)
_PRIMORIAL = prod(_SMALL)
_BASES = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)
_PM1 = None  # lazily built p-1 exponents, see _pm1_exponents


def _is_prime(n):
    """Deterministic Miller-Rabin, exact below 2^64."""
    if n < 2:
        return False
    if n % 2 == 0:
        return n == 2
    d = n - 1
    r = (d & -d).bit_length() - 1
    d >>= r
    for a in _BASES:
        if a >= n:
            a %= n
            if a == 0:
                continue
        x = pow(a, d, n)
        if x == 1 or x == n - 1:
            continue
        for _ in range(r - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True


def _pm1_exponents():
    """Exponents for Pollard p-1 stages at bounds 700 and 4000.

    Returns (e700, chunk_to_4000) where e700 is the lcm of 1..700
    and the chunk raises the running value from bound 700 to bound
    4000.  Local timing on random semiprimes showed a further stage
    to bound 12000 cost more in pow() time than the rho iterations
    it saved, so the stages stop at 4000.
    """
    global _PM1
    if _PM1 is None:
        totals = [1, 1]
        bounds = (700, 4000)
        for p in _sieve(4000):
            for i, bound in enumerate(bounds):
                if p <= bound:
                    q = p
                    while q * p <= bound:
                        q *= p
                    totals[i] *= q
        _PM1 = (totals[0], totals[1] // totals[0])
    return _PM1


def _rho_budget(state, n, budget):
    """Run Brent's rho for at most `budget` polynomial evaluations.

    `state` is a mutable list so a later call resumes exactly where
    this one paused.  Returns a nontrivial factor, or None when the
    budget runs out first.
    """
    y, c, x, r, k, q, phase, adv = state
    steps = 0
    while steps < budget:
        if phase == 0:
            # Advance y by r steps from the snapshot x, no gcd yet:
            # this half of Brent's scheme needs only one mulmod a step.
            take = adv if adv < budget - steps else budget - steps
            t = take
            while t >= 8:
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                t -= 8
            while t:
                y = (y * y + c) % n
                t -= 1
            steps += take
            adv -= take
            if adv == 0:
                phase = 1
                k = 0
                q = 1
        else:
            # Check phase: accumulate the product of (y - x) over a
            # batch and take one gcd per batch.
            batch = r - k
            if batch > 32:
                batch = 32
            ys = y
            t = batch
            while t >= 8:
                y = (y * y + c) % n
                q = q * (y - x) % n
                y = (y * y + c) % n
                q = q * (y - x) % n
                y = (y * y + c) % n
                q = q * (y - x) % n
                y = (y * y + c) % n
                q = q * (y - x) % n
                y = (y * y + c) % n
                q = q * (y - x) % n
                y = (y * y + c) % n
                q = q * (y - x) % n
                y = (y * y + c) % n
                q = q * (y - x) % n
                y = (y * y + c) % n
                q = q * (y - x) % n
                t -= 8
            while t:
                y = (y * y + c) % n
                q = q * (y - x) % n
                t -= 1
            steps += batch
            k += batch
            g = gcd(q, n)
            if g > 1:
                if g < n:
                    return g
                # Both factors landed in one batch: replay it slowly.
                yy = ys
                for _ in range(batch):
                    yy = (yy * yy + c) % n
                    g = gcd(yy - x, n)
                    if g > 1:
                        break
                if 1 < g < n:
                    return g
                # Degenerate polynomial for this n; restart with a
                # different constant and keep going.
                c += 2
                y = 2
                x = 2
                r = 16
                adv = 16
                phase = 0
                k = 0
                q = 1
                continue
            if k >= r:
                r *= 2
                x = y
                adv = r
                phase = 0
    state[:] = (y, c, x, r, k, q, phase, adv)
    return None


def _find_factor(n):
    """One nontrivial factor of composite n, stages interleaved."""
    # y, c, x, r, k, q, phase, adv
    state = [2, 1, 2, 16, 0, 1, 0, 16]
    # Rho first: it clears medium factors (up to ~2^24) for less
    # than a p-1 stage would cost, and its progress is kept.
    d = _rho_budget(state, n, 3500)
    if d:
        return d
    # Pollard p-1 up to bound 4000, in two gcd-checked chunks.
    e700, chunk4000 = _pm1_exponents()
    a = pow(2, e700, n)
    g = gcd(a - 1, n)
    if 1 < g < n:
        return g
    if g == 1:
        a = pow(a, chunk4000, n)
        g = gcd(a - 1, n)
        if 1 < g < n:
            return g
    # Rho to completion; it always terminates for composite n.
    while True:
        d = _rho_budget(state, n, 1 << 30)
        if d:
            return d


def _factor(n):
    """Prime factors of n (with multiplicity), unsorted."""
    if n == 1:
        return []
    if _is_prime(n):
        return [n]
    root = isqrt(n)
    if root * root == n:
        return _factor(root) + _factor(root)
    # A few Fermat steps catch factor pairs that lie close together.
    a = root
    for _ in range(12):
        a += 1
        b2 = a * a - n
        b = isqrt(b2)
        if b * b == b2 and a - b > 1:
            return _factor(a - b) + _factor(a + b)
    d = _find_factor(n)
    return _factor(d) + _factor(n // d)


def _solve_one(x):
    factors = []
    twos = (x & -x).bit_length() - 1
    if twos:
        factors.extend([2] * twos)
        x >>= twos
    if x > 1:
        g = gcd(x, _PRIMORIAL)
        if g > 1:
            # g holds each prime factor up to 1000 exactly once;
            # walk the small primes to recover multiplicities.
            for p in _SMALL[1:]:
                if g == 1 or x == 1:
                    break
                if p * p > g:
                    p = g
                    while x % p == 0:
                        x //= p
                        factors.append(p)
                    break
                if g % p == 0:
                    while g % p == 0:
                        g //= p
                    while x % p == 0:
                        x //= p
                        factors.append(p)
        if x > 1:
            factors.extend(_factor(x))
    factors.sort()
    return " ".join(map(str, factors))


def main():
    # The server mounts the case at /input and /output; the kit's
    # process driver hands the same directories over as environment
    # variables instead, so honour those when they are set.
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    name = os.listdir(in_dir)[0]
    with open(os.path.join(in_dir, name), "rb") as fh:
        numbers = list(map(int, fh.read().split()))
    cache = {}
    lines = []
    for x in numbers[1 : 1 + numbers[0]]:
        line = cache.get(x)
        if line is None:
            line = _solve_one(x)
            cache[x] = line
        lines.append(line)
    out_name = name[:-3] + ".out" if name.endswith(".in") else name + ".out"
    with open(os.path.join(out_dir, out_name), "w") as fh:
        fh.write("\n".join(lines))
        fh.write("\n")


if __name__ == "__main__":
    main()
