"""Divisor-sum sprint entry.

Strategy, in order of how often each stage decides a number:
a primorial gcd screens out every prime factor under a thousand
in one C call, a size-tiered deterministic Miller-Rabin test
settles primality exactly below 2**64, and Brent's variant of
Pollard rho splits whatever composite is left.  Sigma then falls
out of the prime exponents multiplicatively.
"""

import os
from math import gcd, isqrt, prod


def _sieve(bound=997):
    flags = bytearray(b"\x01") * (bound + 1)
    flags[0] = flags[1] = 0
    for cand in range(2, isqrt(bound) + 1):
        if flags[cand]:
            step = cand
            start = cand * cand
            flags[start::step] = bytes((bound - start) // step + 1)
    return [value for value, keep in enumerate(flags) if keep]


TRIAL_PRIMES = _sieve()
TRIAL_PRODUCT = prod(TRIAL_PRIMES)

# Sinclair's seven bases: exact for every integer below 2**64.
WIDE_BASES = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)


def _mr_passes(value, base, odd_part, halvings):
    residue = pow(base, odd_part, value)
    if residue == 1 or residue == value - 1:
        return True
    for _ in range(halvings - 1):
        residue = residue * residue % value
        if residue == value - 1:
            return True
    return False


def prime_p(value):
    """Exact primality; small factors are already stripped."""
    if value < 2:
        return False
    if value % 2 == 0:
        return value == 2
    odd_part = value - 1
    halvings = (odd_part & -odd_part).bit_length() - 1
    odd_part >>= halvings
    if value < 1 << 32:
        witnesses = (2, 7, 61)
    elif value < 341550071728321:
        witnesses = (2, 3, 5, 7, 11, 13, 17)
    else:
        witnesses = WIDE_BASES
    for witness in witnesses:
        reduced = witness % value
        if reduced and not _mr_passes(value, reduced, odd_part, halvings):
            return False
    return True


def _rho_split(value):
    """One nontrivial factor of an odd composite, Brent style."""
    if value % 3 == 0:
        return 3
    increment = 1
    while True:
        walker = 2
        span = 1
        product = 1
        found = 1
        anchor = walker
        saved = walker
        while found == 1:
            anchor = walker
            for _ in range(span):
                walker = (walker * walker + increment) % value
            offset = 0
            while offset < span and found == 1:
                saved = walker
                batch = min(256, span - offset)
                for _ in range(batch):
                    walker = (walker * walker + increment) % value
                    product = product * abs(anchor - walker) % value
                found = gcd(product, value)
                offset += batch
            span <<= 1
        if found == value:
            found = 1
            while found == 1:
                saved = (saved * saved + increment) % value
                found = gcd(abs(anchor - saved), value)
        if found != value:
            return found
        increment += 1


def _collect(value, exponents, weight=1):
    """Add value's prime factorisation into exponents, weighted."""
    if value == 1:
        return
    if prime_p(value):
        exponents[value] = exponents.get(value, 0) + weight
        return
    root = isqrt(value)
    if root * root == value:
        _collect(root, exponents, weight * 2)
        return
    piece = _rho_split(value)
    _collect(piece, exponents, weight)
    _collect(value // piece, exponents, weight)


_MEMO = {}


def sigma_of(number):
    cached = _MEMO.get(number)
    if cached is not None:
        return cached
    rest = number
    exponents = {}
    if gcd(rest, TRIAL_PRODUCT) != 1:
        for prime in TRIAL_PRIMES:
            if prime * prime > rest:
                break
            tally = 0
            while rest % prime == 0:
                rest //= prime
                tally += 1
            if tally:
                exponents[prime] = tally
            if rest == 1:
                break
    if rest > 1:
        _collect(rest, exponents)
    answer = 1
    for prime, exponent in exponents.items():
        answer *= (pow(prime, exponent + 1) - 1) // (prime - 1)
    _MEMO[number] = answer
    return answer


def render(payload):
    fields = payload.split()
    if not fields:
        return ""
    wanted = int(fields[0])
    chosen = fields[1:1 + wanted]
    lines = [str(sigma_of(int(field))) for field in chosen]
    return "\n".join(lines) + "\n"


def run():
    input_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    output_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    listing = []
    if os.path.isdir(input_dir):
        listing = [name for name in os.listdir(input_dir)
                   if name.endswith(".in")]
    if not listing:
        import sys
        sys.stdout.write(render(sys.stdin.buffer.read()))
        return
    case_name = sorted(listing)[0]
    with open(os.path.join(input_dir, case_name), "rb") as handle:
        payload = handle.read()
    os.makedirs(output_dir, exist_ok=True)
    target = os.path.join(output_dir, case_name[:-3] + ".out")
    with open(target, "w") as handle:
        handle.write(render(payload))


if __name__ == "__main__":
    run()
