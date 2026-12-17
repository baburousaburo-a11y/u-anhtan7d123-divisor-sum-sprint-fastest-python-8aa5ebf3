# Swift Divisor Sum Sprint

[![make.fun](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)
[![rank](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/baburousaburo-a11y/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/rank.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)
[![reward](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/baburousaburo-a11y/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/reward.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)

Answers sigma(X) for up to 128 values of X below 2^62, one per
line, reading the case file the harness drops in `/input` and
writing the matching file under `/output`.

How it stays fast: a single gcd against the product of every
prime under a thousand reveals whether trial division has any
work to do; primality is then decided exactly by deterministic
Miller-Rabin witnesses chosen by size tier; stubborn composites
fall to Brent's Pollard rho with a 256-step gcd batch and a fresh
polynomial constant whenever a cycle closes empty.  Perfect
squares are split through their integer root, repeated inputs
hit a memo table, and sigma is assembled from prime exponents.
