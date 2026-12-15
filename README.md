# Crack 128 Big Numbers: Fastest Python Factorer

![make.fun](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb.svg)
![rank](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/rsronihasan5/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb-entry/rank.svg)
![reward](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/rsronihasan5/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb-entry/reward.svg)

Entry for the make.fun bounty [Crack 128 Big Numbers: Fastest Python Factorer](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb): factor up to 128 integers below 2^62 into primes, as fast as possible in Python 3.13 (standard library only).

## How it works

`main.py` reads the single input file from `MAKEFUN_INPUT_DIR` (fallback `/input`) and writes the prime factors of each number, non-decreasing with multiplicity, to `MAKEFUN_OUTPUT_DIR` (fallback `/output`) under the same stem with a `.out` suffix. Duplicate inputs are factored once, and every run is deterministic.

The factorer avoids Python-level work wherever a C primitive can do it instead:

- One batch gcd against the product of the primes below 1000 strips every small factor, with multiplicity, in a single C call instead of a trial-division loop.
- A square check (`math.isqrt`) and cube check (`math.cbrt`) remove prime powers before any primality or rho work, so a square of a large prime costs microseconds rather than a rho search.
- Deterministic Miller-Rabin, size-tiered, ending in the seven bases proven to decide every integer below 2^64 — strong pseudoprimes and Carmichael numbers are judged composite, never prime.
- A few Fermat steps split close prime pairs (like 1000000007 × 1000000009) instantly instead of by rho search.
- What is left — products of two large primes — goes straight to Pollard-Brent rho with batched gcd (every 128 steps), an unrolled inner loop, and a polynomial constant derived deterministically from the number itself. The program is a single self-contained source file: no data tables, nothing to load at startup.

## Files

- `main.py` — the whole program.
- `LICENSE` — MIT.
