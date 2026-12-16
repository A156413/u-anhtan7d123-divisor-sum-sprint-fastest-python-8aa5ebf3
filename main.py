"""Sum of divisors sigma(X) for up to 128 integers below 2^62.

Strategy, tuned for the mix the brief names (primes, semiprimes, prime
powers, smooth composites):

* strip small prime factors by direct trial division,
* take one gcd against the primorial of the primes 101..997 to reveal
  every mid-sized prime factor at once (skipped when trial division
  already proved the leftover prime),
* spot perfect squares and cubes with exact root checks so prime
  powers never reach the rho search,
* decide primality with Miller-Rabin bases tiered by size (the
  seven-base set deterministic for every n < 2^64 only where the
  smaller proven sets run out; built-in pow does the modular
  exponentiation in C),
* split what is left with Pollard's rho in Brent's form, batching the
  gcd over 128 steps, retrying with the next polynomial constant
  whenever a cycle closes without exposing a factor.

Only the standard library is used.  Input comes from the single .in
file in MAKEFUN_INPUT_DIR (default /input); answers go to the matching
.out file in MAKEFUN_OUTPUT_DIR (default /output).
"""

import os
from math import gcd, isqrt, prod


def _primes_upto(limit):
    sieve = bytearray(b"\x01") * (limit + 1)
    sieve[0:2] = b"\x00\x00"
    for i in range(2, isqrt(limit) + 1):
        if sieve[i]:
            sieve[i * i:limit + 1:i] = b"\x00" * len(range(i * i, limit + 1, i))
    return [i for i in range(2, limit + 1) if sieve[i]]


_PRIMES = _primes_upto(1000)
# Trial-divide by the primes up to 97 directly (25 cheap remainders),
# then take one gcd against the product of the primes from 101 to 997:
# that single C-level gcd (~1 us) reveals every prime factor in that
# range at once, where 143 more trial divisions would cost ~9 us and
# rho would need up to sqrt(997) ~ 32 iterations to find one.
SMALL_PRIMES = tuple(_PRIMES[:25])
MID_PRIMES = _PRIMES[25:]
MID_PRIMORIAL = prod(MID_PRIMES)

# Miller-Rabin base sets, each proven deterministic below its bound.
# The last set decides every n < 2^64; the smaller ones save two to
# four modular exponentiations on the many mid-sized leftovers.
MR_TIERS = (
    (4759123141, (2, 7, 61)),
    (2152302898747, (2, 3, 5, 7, 11)),
)
MR_BASES_64 = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)

RHO_BATCH = 128


def is_prime(n):
    """Deterministic Miller-Rabin for n < 2^64 (n odd, no small factor)."""
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    bases = MR_BASES_64
    for bound, tier in MR_TIERS:
        if n < bound:
            bases = tier
            break
    nm1 = n - 1
    for a in bases:
        if a >= n:
            a %= n
            if a == 0:
                continue
        x = pow(a, d, n)
        if x == 1 or x == nm1:
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == nm1:
                break
        else:
            return False
    return True


def rho_split(n):
    """Return a nontrivial factor of composite n via Brent's rho."""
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
                step = RHO_BATCH if r - k > RHO_BATCH else r - k
                # Accumulate eight differences between reductions of
                # q: q stays under ~560 bits, and skipping seven of
                # every eight modular multiplications is a small net
                # win.  step is a power of two or RHO_BATCH, so
                # step >= 8 implies step is a multiple of 8.
                if step >= 8:
                    for _ in range(step // 8):
                        y = (y * y + c) % n
                        q *= x - y
                        y = (y * y + c) % n
                        q *= x - y
                        y = (y * y + c) % n
                        q *= x - y
                        y = (y * y + c) % n
                        q *= x - y
                        y = (y * y + c) % n
                        q *= x - y
                        y = (y * y + c) % n
                        q *= x - y
                        y = (y * y + c) % n
                        q *= x - y
                        y = (y * y + c) % n
                        q = q * (x - y) % n
                else:
                    for _ in range(step):
                        y = (y * y + c) % n
                        q = q * (x - y) % n
                g = gcd(q, n)
                k += RHO_BATCH
            r <<= 1
            if r > (1 << 24):
                break
        if g == n:
            # The batch swallowed both factors (or the cycle closed):
            # replay the last batch one step at a time.
            g = 1
            guard = 0
            while g == 1 and guard <= RHO_BATCH + 2:
                ys = (ys * ys + c) % n
                g = gcd(x - ys, n)
                guard += 1
        if 1 < g < n:
            return g
        c += 1


def collect(n, factors):
    """Add the prime factorisation of n (> 1, small factors stripped)
    into the dict `factors` mapping prime -> exponent."""
    stack = [n]
    while stack:
        m = stack.pop()
        if m == 1:
            continue
        if m < 1000000:
            # Every prime factor of m exceeds 997 (sigma stripped the
            # rest, and splits/roots inherit that), so a composite m
            # would be at least 1009^2 > 10^6: m itself is prime.
            factors[m] = factors.get(m, 0) + 1
            continue
        root = isqrt(m)
        if root * root == m:
            # Factor the root once, then double its exponents.  The
            # root inherits the "no factor <= 997" property, and
            # collect() handles it like any other leftover.
            sub = {}
            collect(root, sub)
            for p, e in sub.items():
                factors[p] = factors.get(p, 0) + 2 * e
            continue
        # Perfect cube (a prime above 1000 cubed, say): the float cube
        # root is within a couple of units at this size, and checking
        # the neighbours exactly costs far less than either the
        # Miller-Rabin test below or rho's ~sqrt(p) iterations, so it
        # goes first.  Squares were handled above; higher odd powers
        # of a large prime do not fit under 2^62.
        approx = round(m ** (1.0 / 3.0))
        for cand in (approx - 2, approx - 1, approx, approx + 1, approx + 2):
            if cand > 1 and cand * cand * cand == m:
                sub = {}
                collect(cand, sub)
                for p, e in sub.items():
                    factors[p] = factors.get(p, 0) + 3 * e
                break
        else:
            if is_prime(m):
                factors[m] = factors.get(m, 0) + 1
                continue
            d = rho_split(m)
            stack.append(d)
            stack.append(m // d)


def sigma(n):
    """Sum of all positive divisors of n."""
    factors = {}
    m = n
    proven_prime = False
    for p in SMALL_PRIMES:
        if p * p > m:
            # No prime at or below sqrt(m) divides m: m is prime and
            # the primorial gcd below would only confirm it.
            proven_prime = m > 1
            break
        if m % p == 0:
            e = 0
            while m % p == 0:
                m //= p
                e += 1
            factors[p] = e
            if m == 1:
                break
    if m > 1 and not proven_prime:
        # One gcd against the primorial of 101..997: the result holds
        # each prime in that range dividing m, once.  Factor that
        # (small) gcd by trial division and divide the full powers
        # out of m.
        g = gcd(m, MID_PRIMORIAL)
        if g > 1:
            rest = g
            for p in MID_PRIMES:
                if p * p > rest:
                    break
                if rest % p == 0:
                    rest //= p
                    e = 0
                    while m % p == 0:
                        m //= p
                        e += 1
                    factors[p] = e
                    if rest == 1:
                        break
            if rest > 1:
                # rest is prime: a composite rest would show a factor
                # at or below its square root in the loop above.
                e = 0
                while m % rest == 0:
                    m //= rest
                    e += 1
                factors[rest] = e
    if m > 1:
        if proven_prime or m < 1000000:
            # Either trial division proved it, or no prime factor at
            # or below 997 remains and a composite below 10^6 would
            # need one: m is prime.
            factors[m] = factors.get(m, 0) + 1
        else:
            collect(m, factors)
    total = 1
    for p, e in factors.items():
        # 1 + p + ... + p^e; the e == 1 case is the common one.
        total *= p + 1 if e == 1 else (pow(p, e + 1) - 1) // (p - 1)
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
    with open(os.path.join(in_dir, name), "rb") as fh:
        tokens = fh.read().split()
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
    with open(out_path, "w") as fh:
        fh.write("\n".join(lines))
        if lines:
            fh.write("\n")
    os.chmod(out_path, 0o644)


if __name__ == "__main__":
    main()
