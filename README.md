# Crack 128 Big Numbers: Fastest Python Factorer

[![make.fun bounty](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![rank](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/aqolbi488/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/rank.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![reward](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/aqolbi488/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/reward.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)

A fast prime factorizer for up to 128 integers, each between 2 and
2^62 - 1. For every input number it writes the prime factors in
non-decreasing order, with multiplicity, space-separated, one line
per number.

## Approach

- Repeated input values are factored once and reused.
- Trial division by the primes up to 97 strips small factors.
- Perfect squares and cubes are split directly, so prime powers
  never reach the rho search.
- Primality is decided by deterministic Miller-Rabin: small base
  sets below their proven bounds, and the known seven-base set that
  decides every number below 2^64 above them, so strong
  pseudoprimes and Carmichael numbers are judged correctly.
- Remaining composites go to Pollard's rho with Brent's cycle
  search and batched gcd. Several pairwise-coprime jobs run packed
  into one sequence modulo their product (capped near 512 bits):
  the residues modulo each job are exactly that job's own rho
  sequence, so one Python loop advances many factorizations at
  once, and a job splits off as soon as its factor shows up in the
  batched gcd. Jobs sharing a factor with the batch product split
  for free on that gcd.

## How to run

The program is `main.py` (Python 3.13, standard library only). It
reads the only `.in` file in `MAKEFUN_INPUT_DIR` (falling back to
`/input`) and writes the matching `.out` file in
`MAKEFUN_OUTPUT_DIR` (falling back to `/output`):

```sh
MAKEFUN_INPUT_DIR=in MAKEFUN_OUTPUT_DIR=out python3.13 -P -s main.py
```

Input format: the first line is N (1 to 128), followed by N lines,
each holding one integer X with 2 <= X <= 2^62 - 1.
