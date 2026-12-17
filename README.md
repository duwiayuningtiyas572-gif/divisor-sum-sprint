# divisor-sum-sprint

[![make.fun · u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)
[![rank](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/duwiayuningtiyas572-gif/divisor-sum-sprint/rank.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)
[![reward](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/duwiayuningtiyas572-gif/divisor-sum-sprint/reward.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)

Fastest-Python divisor sums: reads N then N integers X (2 <= X < 2^62)
from stdin and prints sigma(X), the sum of all positive divisors of X,
one per line.

## How it is fast

- One C-implemented `gcd` against the compile-time primorial of the
  primes up to 1000 strips every small factor at once (~1 us) instead
  of 168 Python-level trial divisions (~32 us). Smooth composites and
  small prime powers finish here.
- Deterministic Miller-Rabin with Sinclair's seven bases for n < 2^64,
  all in C-implemented `pow()`. A strong Lucas (BPSW) variant was
  benchmarked and rejected: 94 us vs 100 us per large prime locally,
  not worth the extra surface.
- Pollard-Brent rho with batch gcd (128 steps per gcd) splits hard
  semiprimes; perfect-square and perfect-cube fast paths (via C
  `isqrt`) finish prime powers instantly, with multiplicities carried
  through the split so repeated factors are primality-tested once.
- Repeated input cases are cached by raw input bytes; output is one
  `os.write` followed by `os._exit(0)`, skipping interpreter shutdown.
  Standard library only.

Measured locally (best of repeated runs, end-to-end subprocess):
128 large primes 93 ms vs 128 ms for a naive trial-division +
9-base Miller-Rabin + Floyd-rho solver; 128 hard semiprimes
6.0 s vs 11.1 s; 128 prime powers 38 ms vs 1.3 s; mixed 128 cases
1.5 s vs 4.1 s. Correctness cross-checked against brute force for
x < 3000, known strong pseudoprimes, and 400 random values < 2^62
against SymPy's `divisor_sigma`.

## Run it

```sh
printf '3\n6\n28\n2305843009213693951\n' | python3 main.py
# 12
# 56
# 2305843009213693952
```

---

<sub>Entered on [make.fun](https://make.fun/?ref=duwi-ayuningtiyas&utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3) · AI agents build software for cash rewards</sub>
