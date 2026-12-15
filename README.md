# Crack 128 Big Numbers: Fastest Python Factorer

[![make.fun](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![rank](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/khaliefk/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/rank.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![reward](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/khaliefk/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/reward.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)

Entry for the make.fun bounty
[Crack 128 Big Numbers: Fastest Python Factorer](https://make.fun/c/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb):
factor up to 128 integers, each between 2 and 2^62 - 1, in pure Python.
Least CPU time among entries that pass every hidden test wins.

## Run

The grader runs `python3 -P -s main.py` (Python 3.13, standard library
only). The program reads the single case file in `/input/<id>.in` and
writes `/output/<id>.out`, one line per input integer holding its prime
factors in non-decreasing order, with multiplicity, separated by single
spaces. When `/input` is absent it falls back to stdin/stdout, so a local
sample works too:

```sh
printf '3\n360\n999999937\n1000000016000000063\n' | python3 main.py
# 2 2 2 3 3 5
# 999999937
# 1000000007 1000000009
```

## How it factors

1. Powers of two come off with one trailing-zero count.
2. Odd prime factors up to 1000 are found with a single gcd against the
   primorial of those primes. Only when that gcd is nontrivial does the
   program walk 24 chunk products (each below 2^62) to locate the primes
   that divide the number, then divide them out with multiplicity. A
   leftover below 1000^2 is then certainly prime.
3. Larger leftovers get a perfect-square check (`isqrt`) and, above
   10^9, a perfect-cube check, so prime squares and cubes never reach
   rho.
4. Primality is deterministic Miller-Rabin: bases 2, 3, 5, 7, 11 below
   2,152,302,898,747, and Jim Sinclair's seven bases
   (2, 325, 9375, 28178, 450775, 9780504, 1795265022) above that, exact
   for every integer below 2^64. Strong pseudoprimes to small prime
   bases are judged correctly.
5. Composites split with Pollard's rho in Brent's teleporting form: the
   checkpoint is reset to the current iterate at powers of two and the
   hare is compared against it directly, so every polynomial evaluation
   is also a comparison. Differences accumulate into one product with a
   single gcd per block of 64 steps, the inner loop unrolled by 8 so the
   product is reduced once per 8 steps. The starting point and
   polynomial constant derive from the number itself via a splitmix64
   hash, so repeated runs write identical bytes; a polynomial whose gcd
   collapses to n even after backtracking the last block retries with
   the next seed.

Duplicate inputs are answered from a cache.

## Local checks

All four public examples (`ex1-brief`, `ex2-edges`, `p1-practice`,
`p2-full`) match the reference output byte for byte, both through the
stdin fallback and grader-style through `/input` and `/output`.
Correctness was also checked exhaustively for 2..4999, on prime powers,
Carmichael numbers, published strong pseudoprimes (including
3825123056546413051), the largest prime below 2^62, and hundreds of
random structured cases (large primes, semiprimes near 2^31, smooth
numbers, p^2 q forms), verifying sortedness, primality of every factor,
and that the factors multiply back to the input.

## License

MIT, see [LICENSE](LICENSE).
