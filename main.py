"""Crack 128 Big Numbers: fastest Python factorer.

Input/output contract: read the single case file in /input and write
prime factors (non-decreasing, with multiplicity, space separated, one
line per input integer) to /output under the matching name.  With no
/input directory present, read stdin and write stdout instead, which
keeps local sample runs simple.

Algorithm outline, tuned for batches of up to 128 integers below 2^62
where least CPU time wins.  Cheap exact tests run first, and Pollard
rho only sees the hard leftovers:

1. Powers of two come off with one trailing-zero count.
2. Odd prime factors up to 1000 are found with a single gcd against the
   primorial of those primes.  Only when that gcd is nontrivial do we walk
   24 chunk products (each below 2^62) to locate the primes that divide the
   number, then divide them out with multiplicity.  A leftover below
   1000^2 is then certainly prime, no primality test needed.
3. Larger leftovers get a perfect-square check (isqrt) and, above 10^9, a
   perfect-cube check, so prime squares and cubes never reach rho.
4. Primality is deterministic Miller-Rabin: bases 2, 3, 5, 7, 11 below
   2,152,302,898,747, and Jim Sinclair's seven bases
   (2, 325, 9375, 28178, 450775, 9780504, 1795265022) above that, which are
   exact for every integer below 2^64.  Strong pseudoprimes to small prime
   bases are therefore judged correctly.
5. Composites split with Pollard's rho in Brent's teleporting form: the
   checkpoint x is reset to the current iterate at powers of two and the
   hare is compared against it directly, so every polynomial evaluation is
   also a comparison (the advance-then-compare form wastes half of them).
   Differences are accumulated into one product and a single gcd is taken
   per block of 64 steps.  The starting point and polynomial constant are
   derived from the number itself with a splitmix64 hash, so runs are
   byte-for-byte deterministic; a failed polynomial (gcd collapses to n
   even after backtracking the last block) retries with the next seed.

Duplicate inputs are answered from a cache.  Standard library only.
"""

import os
import sys
from math import gcd, isqrt

# Odd primes up to 1000, their product, and chunk products (each < 2^62)
# given as (product, first index, one past last index) into _PRIMES.
_PRIMES = (3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61, 67, 71, 73, 79, 83, 89, 97, 101, 103, 107, 109, 113, 127, 131, 137, 139, 149, 151, 157, 163, 167, 173, 179, 181, 191, 193, 197, 199, 211, 223, 227, 229, 233, 239, 241, 251, 257, 263, 269, 271, 277, 281, 283, 293, 307, 311, 313, 317, 331, 337, 347, 349, 353, 359, 367, 373, 379, 383, 389, 397, 401, 409, 419, 421, 431, 433, 439, 443, 449, 457, 461, 463, 467, 479, 487, 491, 499, 503, 509, 521, 523, 541, 547, 557, 563, 569, 571, 577, 587, 593, 599, 601, 607, 613, 617, 619, 631, 641, 643, 647, 653, 659, 661, 673, 677, 683, 691, 701, 709, 719, 727, 733, 739, 743, 751, 757, 761, 769, 773, 787, 797, 809, 811, 821, 823, 827, 829, 839, 853, 857, 859, 863, 877, 881, 883, 887, 907, 911, 919, 929, 937, 941, 947, 953, 967, 971, 977, 983, 991, 997)
_CHUNKS = ((307444891294245705, 0, 14), (3749562977351496827, 14, 24), (4343678784233766587, 24, 33), (538945254996352681, 33, 41), (3534749459194562711, 41, 49), (61247129307885343, 49, 56), (166996819598798201, 56, 63), (473141564456317433, 63, 70), (1101659633899205489, 70, 77), (2370246348458581727, 77, 84), (4340108409515894501, 84, 91), (15916020492768661, 91, 97), (27616086651273059, 97, 103), (41286304414422503, 103, 109), (57479418703449703, 109, 115), (79639838960691551, 115, 121), (114177508858406251, 121, 127), (166344120115920749, 127, 133), (229547234998513507, 133, 139), (315199737746363081, 139, 145), (418706125428900509, 145, 151), (552511361260261967, 151, 157), (747167199075879979, 157, 163), (948892238557, 163, 167))
_PRIMORIAL = 9795170322499541715631254099103190523061986195294684111941302664484333158189935330925975824394741160798114779557718009574594764862607633364146141495426324511681365696202008969571005479130696817479735741878598360836121705033559258113830566567596244424494957446078594154339948437568719759669451984047452774875193203553016918293330341769600505817958950019952247532601649874771492996567334907402659237040290603945562955


def _is_prime(n):
    """Deterministic Miller-Rabin for n < 2^64.

    Precondition: n is odd, at least 10^6, and has no prime factor
    at most 1000 (the caller strips those first).
    """
    if n < 2152302898747:
        bases = (2, 3, 5, 7, 11)
    else:
        bases = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    nm1 = n - 1
    for a in bases:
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


def _rho(n):
    """Return a nontrivial factor of composite n (no factor <= 1000)."""
    attempt = 0
    while True:
        # splitmix64 of n and the attempt counter: deterministic per input.
        z = (n + attempt * 0x9E3779B97F4A7C15 + 0x9E3779B97F4A7C15) & 0xFFFFFFFFFFFFFFFF
        z = ((z ^ (z >> 30)) * 0xBF58476D1CE4E5B9) & 0xFFFFFFFFFFFFFFFF
        z = ((z ^ (z >> 27)) * 0x94D049BB133111EB) & 0xFFFFFFFFFFFFFFFF
        z ^= z >> 31
        y = z % n
        c = 1 + (z >> 32) % (n - 3)
        g = 1
        r = 1
        x = ys = y
        while g == 1:
            x = y
            k = 0
            while k < r:
                ys = y
                q = 1
                i = 64 if r - k > 64 else r - k
                # Unrolled by 8: one modular reduction of q per 8 steps
                # instead of one per step.
                while i >= 8:
                    y = (y * y + c) % n
                    d1 = x - y
                    y = (y * y + c) % n
                    d2 = x - y
                    y = (y * y + c) % n
                    d3 = x - y
                    y = (y * y + c) % n
                    d4 = x - y
                    y = (y * y + c) % n
                    d5 = x - y
                    y = (y * y + c) % n
                    d6 = x - y
                    y = (y * y + c) % n
                    d7 = x - y
                    y = (y * y + c) % n
                    q = q * d1 * d2 * d3 * d4 * d5 * d6 * d7 * (x - y) % n
                    i -= 8
                while i:
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                    i -= 1
                g = gcd(q, n)
                if g != 1:
                    break
                k += 64
            r <<= 1
        if g == n:
            # A factor hides in the last block; replay it step by step.
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd(x - ys, n)
        if g != n:
            return g
        attempt += 1


def _factor(n):
    """Prime factors of n >= 2, non-decreasing, with multiplicity."""
    out = []
    tz = (n & -n).bit_length() - 1
    if tz:
        out = [2] * tz
        n >>= tz
        if n == 1:
            return out
    if gcd(n, _PRIMORIAL) > 1:
        for chunk, lo, hi in _CHUNKS:
            if gcd(n, chunk) > 1:
                for i in range(lo, hi):
                    p = _PRIMES[i]
                    while n % p == 0:
                        out.append(p)
                        n //= p
                    if n == 1:
                        return out
    if n == 1:
        return out
    stack = [n]
    while stack:
        m = stack.pop()
        if m < 1000000:
            # Every prime factor exceeds 1000, so m cannot be composite.
            out.append(m)
            continue
        r = isqrt(m)
        if r * r == m:
            stack.append(r)
            stack.append(r)
            continue
        if m > 1000000000:
            c = round(m ** (1.0 / 3.0))
            if c * c * c == m:
                stack.append(c)
                stack.append(c)
                stack.append(c)
                continue
            c -= 1
            if c * c * c == m:
                stack.append(c)
                stack.append(c)
                stack.append(c)
                continue
            c += 2
            if c * c * c == m:
                stack.append(c)
                stack.append(c)
                stack.append(c)
                continue
        if _is_prime(m):
            out.append(m)
            continue
        d = _rho(m)
        stack.append(d)
        stack.append(m // d)
    out.sort()
    return out


def main():
    try:
        name = os.listdir("/input")[0]
        with open("/input/" + name, "rb") as f:
            data = f.read()
    except (OSError, IndexError):
        name = None
        data = sys.stdin.buffer.read()
    nums = data.split()
    if not nums:
        return
    vals = nums[1:1 + int(nums[0])]
    cache = {}
    lines = []
    for tok in vals:
        v = int(tok)
        line = cache.get(v)
        if line is None:
            line = " ".join(map(str, _factor(v)))
            cache[v] = line
        lines.append(line)
    out = ("\n".join(lines) + "\n").encode()
    if name is None:
        sys.stdout.buffer.write(out)
    else:
        out_name = name[:-3] + ".out" if name.endswith(".in") else name + ".out"
        with open("/output/" + out_name, "wb") as f:
            f.write(out)


if __name__ == "__main__":
    main()
