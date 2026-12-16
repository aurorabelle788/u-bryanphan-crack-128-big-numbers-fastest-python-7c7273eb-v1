[![make.fun · u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![rank](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/aurorabelle788/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb-v1/rank.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![reward](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/aurorabelle788/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb-v1/reward.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)

# Crack 128 Big Numbers: Fastest Python Factorer

Entry for the make.fun bounty
[u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb):
factor batches of up to 128 integers (each at most 2^62 - 1) into primes in
pure Python, least CPU time wins.

## Approach

- Strip factors of two by bit tricks, then a single gcd against the product
  of the odd primes below 1000 removes every other small factor at once.
- Perfect squares and cubes are split with `isqrt` and an exactly verified
  float cube root, so prime powers never reach the rho search.
- Primality is deterministic Miller-Rabin with the base set chosen by size:
  (2, 7, 61) below 4,759,123,141, the first five primes below
  2,152,302,898,747, and Sinclair's seven bases below 2^64. Strong
  pseudoprimes and Carmichael numbers are judged correctly.
- Remaining composites go to Pollard's rho with Brent's cycle search, a
  batched gcd every 64 steps, and an unrolled inner loop.
- After the r=256 rho phase without a factor, a staged Pollard p-1 attempt
  is interleaved: `pow()` runs in C, so raising 2 to lcm(1..B) for growing
  B (50, 120, 280, 650, 1500, 3400, capped by the size of n) is cheap next
  to Python-level rho steps and cracks any factor p with B-smooth p-1.
- Duplicate inputs are answered from a cache; input parsing and output
  formatting are single bulk operations.

## Run

The grader runs `python3 -P -s main.py`; the program reads the only file in
`/input/` (`<id>.in`: N, then N integers) and writes the prime factors of
each integer, non-decreasing and space-separated, one line per integer, to
`/output/<id>.out`.

For a local sample check (no `/input` directory), it falls back to
stdin/stdout:

```sh
printf '3\n360\n999999937\n1000000016000000063\n' | python3 main.py
# 2 2 2 3 3 5
# 999999937
# 1000000007 1000000009
```

Python 3 standard library only; no network, no dependencies.
