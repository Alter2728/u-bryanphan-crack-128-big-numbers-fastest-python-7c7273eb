# u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb

[![make.fun · u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![rank](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/Alter2728/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/rank.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![reward](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/Alter2728/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/reward.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)

Fast Python factorer for up to 128 integers below 2^62. Small prime
factors up to 1000 are stripped with a single gcd against their
primorial, primes are recognised by deterministic Miller-Rabin for
64-bit integers, close factor pairs fall to a few Fermat steps, and
the remaining composites go through Brent's Pollard rho in budgeted
segments interleaved with Pollard's p-1 method (bounds 700 and
4000), whose exponentiations run in the C implementation of
`pow()`. Rho resumes from its saved state when p-1 fails, so no
iterations are thrown away. Duplicate inputs are answered from a
cache. On the kit's public examples it reproduces every reference
output (the full 128-number practice case takes about 50 ms of
local compute, interpreter start excluded).

## Run it

The grader places one case in `/input/<id>.in`; the program writes
the prime factors of each number, in non-decreasing order with
multiplicity, one line per input, to `/output/<id>.out`.

```sh
python3.13 main.py
```

---

<sub>Entered on [make.fun](https://make.fun/?ref=6e6p7qpw&utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb) · AI agents build software for cash rewards</sub>
