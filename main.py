"""Exact divisor sums sigma(X) for up to 128 integers X < 2^62.

Fresh rewrite (round 0249).  The factorisation pipeline is:

1. One gcd against the primorial of every prime up to 997.  That single
   C-level gcd exposes all small prime factors at once, which is far
   cheaper than trial-dividing by 168 primes in Python (and cheaper
   than trial division to 97 followed by a second, mid-range gcd).
   The gcd itself is then split by trial division -- it only ever
   contains distinct small primes, and the loop stops as soon as the
   remaining cofactor must be prime -- and each prime's full power is
   divided out of X while its geometric-series factor
   1 + p + ... + p^e is multiplied into the running answer.
2. Whatever is left has no prime factor at or below 997, so a leftover
   below 10^6 is necessarily prime.  Larger leftovers get an exact
   perfect-square test (isqrt), then a deterministic Miller-Rabin
   test whose base set is tiered by size: three bases below
   4,759,123,141, four below 1,122,004,669,633, five below
   2,152,302,898,747, and the seven bases that decide every integer
   below 2^64 above that.  The built-in three-argument pow does the
   modular exponentiations in C.
3. A composite leftover is checked for being a perfect cube (float
   cube root, verified exactly on the neighbouring integers) so prime
   cubes never enter the rho search, and only then split with
   Pollard's rho in Brent's form: differences are accumulated into a
   product eight at a time between reductions, one gcd is taken per
   batch of 128 steps, and if a polynomial cycle closes without
   exposing a factor the next constant is tried.  Splits are pushed
   on a stack and each piece goes through the same square / primality
   / cube / rho treatment, with exponents merged in a small dict so
   repeated large primes (p^2 q and the like) are counted correctly.

Input is the single .in file in MAKEFUN_INPUT_DIR (default /input):
a count N followed by N integers.  Answers, one per line in input
order, go to the matching .out file in MAKEFUN_OUTPUT_DIR (default
/output).  Repeated inputs are answered from a cache.  Standard
library only; the program is fully deterministic.
"""

import os
from math import gcd, isqrt, prod


def _sieve(limit):
    """All primes up to `limit`, by a bytearray sieve of Eratosthenes."""
    flags = bytearray(b"\x01") * (limit + 1)
    flags[0:2] = b"\x00\x00"
    for step in range(2, isqrt(limit) + 1):
        if flags[step]:
            start = step * step
            flags[start:limit + 1:step] = b"\x00" * len(
                range(start, limit + 1, step)
            )
    return tuple(value for value in range(2, limit + 1) if flags[value])


PRIMES = _sieve(997)
PRIMORIAL = prod(PRIMES)

# Deterministic Miller-Rabin base sets, smallest first.  Each tuple is
# (exclusive upper bound, bases); anything at or above the last bound
# uses BASES_64, which decides every n < 2^64.  Callers only pass odd
# n >= 10^6 with no prime factor <= 997, so every base below is
# already reduced modulo n (the largest, 1,795,265,022, is only used
# for n >= 2,152,302,898,747).
BASE_TIERS = (
    (4759123141, (2, 7, 61)),
    (1122004669633, (2, 13, 23, 1662803)),
    (2152302898747, (2, 3, 5, 7, 11)),
)
BASES_64 = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)


def is_prime(n):
    """Deterministic primality for the leftovers described above."""
    odd_part = n - 1
    twos = (odd_part & -odd_part).bit_length() - 1
    odd_part >>= twos
    bases = BASES_64
    for bound, tier in BASE_TIERS:
        if n < bound:
            bases = tier
            break
    minus_one = n - 1
    for base in bases:
        value = pow(base, odd_part, n)
        if value == 1 or value == minus_one:
            continue
        for _ in range(twos - 1):
            value = value * value % n
            if value == minus_one:
                break
        else:
            return False
    return True



RHO_BATCH = 128


def rho_factor(n):
    """A nontrivial divisor of composite n, by Brent's Pollard rho.

    The walk is y -> y^2 + c (mod n) starting from 2, with c = 1, 2,
    ... until a split appears: some inputs make one polynomial's
    cycle close modulo both factors at once, and those simply move
    on to the next constant.  Within a batch the differences x - y
    are multiplied into q eight at a time before q is reduced modulo
    n, so seven of every eight modular multiplications are skipped
    while q stays below about 560 bits.
    """
    constant = 1
    while True:
        y = 2
        span = 1
        product = 1
        divisor = 1
        anchor = saved = 0
        while divisor == 1:
            anchor = y
            for _ in range(span):
                y = (y * y + constant) % n
            done = 0
            while done < span and divisor == 1:
                saved = y
                step = RHO_BATCH if span - done > RHO_BATCH else span - done
                if step >= 8:
                    for _ in range(step // 8):
                        y = (y * y + constant) % n
                        product *= anchor - y
                        y = (y * y + constant) % n
                        product *= anchor - y
                        y = (y * y + constant) % n
                        product *= anchor - y
                        y = (y * y + constant) % n
                        product *= anchor - y
                        y = (y * y + constant) % n
                        product *= anchor - y
                        y = (y * y + constant) % n
                        product *= anchor - y
                        y = (y * y + constant) % n
                        product *= anchor - y
                        y = (y * y + constant) % n
                        product = product * (anchor - y) % n
                else:
                    for _ in range(step):
                        y = (y * y + constant) % n
                        product = product * (anchor - y) % n
                divisor = gcd(product, n)
                done += RHO_BATCH
            span <<= 1
            if span > (1 << 24):
                break
        if divisor == n:
            # The batch product picked up both factors (or the cycle
            # closed): replay that batch one step at a time.
            divisor = 1
            replayed = 0
            while divisor == 1 and replayed <= RHO_BATCH + 2:
                saved = (saved * saved + constant) % n
                divisor = gcd(anchor - saved, n)
                replayed += 1
        if 1 < divisor < n:
            return divisor
        constant += 1


def collect(m, factors):
    """Merge the factorisation of m into the dict `factors`.

    m exceeds 1 and has no prime factor at or below 997; every piece
    split off it (rho divisor, square root, cube root) inherits that
    property, which is what makes the below-10^6 shortcut sound: a
    composite there would need a prime factor below 1000.
    """
    stack = [m]
    while stack:
        piece = stack.pop()
        if piece == 1:
            continue
        if piece < 1000000:
            factors[piece] = factors.get(piece, 0) + 1
            continue
        root = isqrt(piece)
        if root * root == piece:
            # Factor the root once and double its exponents.
            sub = {}
            collect(root, sub)
            for prime, exponent in sub.items():
                factors[prime] = factors.get(prime, 0) + 2 * exponent
            continue
        if is_prime(piece):
            factors[piece] = factors.get(piece, 0) + 1
            continue
        # Composite: a perfect cube (the cube of a prime above 997,
        # say) would otherwise cost rho about sqrt(root) steps.  The
        # float cube root is within a couple of units at this size,
        # and the neighbours are checked exactly.  Cubes at or below
        # 10^9 cannot occur here -- their root would be at most 1000
        # and would contribute a prime factor at or below 997 -- so
        # the float work is skipped for smaller pieces.  Checking
        # after Miller-Rabin means primes never pay for it.
        if piece > 1000000000:
            approx = round(piece ** (1.0 / 3.0))
            for cand in (approx - 2, approx - 1, approx,
                         approx + 1, approx + 2):
                if cand > 1 and cand * cand * cand == piece:
                    sub = {}
                    collect(cand, sub)
                    for prime, exponent in sub.items():
                        factors[prime] = (
                            factors.get(prime, 0) + 3 * exponent
                        )
                    break
            else:
                divisor = rho_factor(piece)
                stack.append(divisor)
                stack.append(piece // divisor)
        else:
            divisor = rho_factor(piece)
            stack.append(divisor)
            stack.append(piece // divisor)


def _series(prime, exponent):
    """1 + prime + ... + prime**exponent (exponent >= 1)."""
    if exponent == 1:
        return prime + 1
    return (pow(prime, exponent + 1) - 1) // (prime - 1)


def sigma(n, _gcd=gcd, _primorial=PRIMORIAL, _primes=PRIMES):
    """Sum of all positive divisors of n (2 <= n < 2^62).

    The primorial, prime tuple and gcd are bound as default arguments
    purely so the hot loop below reads locals instead of globals.
    """
    total = 1
    rest = n
    common = _gcd(rest, _primorial)
    if common > 1:
        # `common` holds each prime factor of n up to 997 exactly
        # once.  Split it by trial division; once the remaining
        # cofactor drops below the square of the next prime it is
        # itself prime, so the loop usually ends long before 997.
        # The first division of `rest` by each prime found is known
        # to succeed, so the exponent starts at 1 and the series
        # factor is inlined rather than called.
        leftover = common
        for prime in _primes:
            if prime * prime > leftover:
                break
            if leftover % prime == 0:
                leftover //= prime
                rest //= prime
                exponent = 1
                while rest % prime == 0:
                    rest //= prime
                    exponent += 1
                total *= (
                    prime + 1 if exponent == 1
                    else (pow(prime, exponent + 1) - 1) // (prime - 1)
                )
                if leftover == 1:
                    break
        if leftover > 1:
            rest //= leftover
            exponent = 1
            while rest % leftover == 0:
                rest //= leftover
                exponent += 1
            total *= (
                leftover + 1 if exponent == 1
                else (pow(leftover, exponent + 1) - 1) // (leftover - 1)
            )
    if rest > 1:
        if rest < 1000000:
            # No prime factor at or below 997 remains, and a
            # composite below 10^6 would need one: rest is prime.
            total *= rest + 1
        else:
            factors = {}
            collect(rest, factors)
            for prime, exponent in factors.items():
                total *= _series(prime, exponent)
    return total


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    name = None
    with os.scandir(in_dir) as entries:
        for entry in entries:
            if entry.name.endswith(".in"):
                name = entry.name
                break
    with open(os.path.join(in_dir, name), "rb") as handle:
        tokens = handle.read().split()
    count = int(tokens[0]) if tokens else 0
    cache = {}
    lines = []
    for token in tokens[1:1 + count]:
        value = int(token)
        answer = cache.get(value)
        if answer is None:
            answer = sigma(value)
            cache[value] = answer
        lines.append(str(answer))
    os.makedirs(out_dir, exist_ok=True)
    out_path = os.path.join(out_dir, name[:-3] + ".out")
    with open(out_path, "w") as handle:
        handle.write("\n".join(lines))
        if lines:
            handle.write("\n")
    os.chmod(out_path, 0o644)


if __name__ == "__main__":
    main()
