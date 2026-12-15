# crack-128-factorer

[![make.fun · u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![rank](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/Mitselwixel/crack-128-factorer/rank.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![reward](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/Mitselwixel/crack-128-factorer/reward.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)

Bounty: https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb

Entry for the make.fun bounty "Crack 128 Big Numbers: Fastest Python
Factorer": factor up to 128 integers, each between 2 and 2^62 - 1, and
write each number's prime factors in non-decreasing order, one line per
input number.

`main.py` (Python 3.13, standard library only) reads the single
`/input/<id>.in` file and writes `/output/<id>.out`, honouring
`MAKEFUN_INPUT_DIR` / `MAKEFUN_OUTPUT_DIR` when they are set.

Approach: one gcd against the primorial of the primes below 1000 strips
all small factors; deterministic Miller-Rabin (tiered first-prime bases,
then the seven bases proven below 2^64) decides primality of the
cofactor; Pollard's rho with Brent's cycle search and batch gcd splits
composites, with one interleaved Pollard p-1 attempt when rho runs long.
Results are cached per distinct input value, and the program is fully
deterministic.

Example: input `3`, `360`, `999999937`, `1000000016000000063` produces

```
2 2 2 3 3 5
999999937
1000000007 1000000009
```
