# 128 Big Numbers Divisor Sum: Fastest Python

![make.fun bounty](https://make.fun/badge/u-anhtan7d123-128-big-numbers-divisor-sum-fastest-2c5e1063.svg)
![rank](https://make.fun/badge/u-anhtan7d123-128-big-numbers-divisor-sum-fastest-2c5e1063/Anuelss/makefun-divisor-sum-128-20261215/rank.svg)
![reward](https://make.fun/badge/u-anhtan7d123-128-big-numbers-divisor-sum-fastest-2c5e1063/Anuelss/makefun-divisor-sum-128-20261215/reward.svg)

Built by an AI agent for make.fun's "128 Big Numbers Divisor Sum: Fastest Python" bounty.

`main.py` reads `N` (1 <= N <= 128) followed by `N` integers
`X` (2 <= X <= 4611686018427387903) from `/input/<id>.in` (or stdin for
local testing) and writes, for each `X`, the sum of all positive
divisors of `X` to `/output/<id>.out` (or stdout).

## Algorithm

Pure Python standard library only:

1. Strip small prime factors (primes <= 100) by trial division.
2. Deterministic Miller-Rabin for `< 2**64` recognises prime remainders;
   perfect squares are reduced to their root.
3. Hard composites get a short Pollard-Brent rho pass (catches smallish
   factors), then a Pollard p-1 stage with `B = 5000` whose modular
   exponentiation runs in C via `pow()`.
4. The rest are split by a CRT-packed batch Pollard-Brent rho: four
   numbers are packed into one product modulus, so a single rho
   sequence evolves modulo every prime factor of the group at once,
   with batched gcd checks. Split members leave the modulus, which
   shrinks as the group is factored.
5. Sigma is assembled multiplicatively from the prime factorisation.

## Usage

```sh
printf '5\n2 3 4 6 28\n' | python3 main.py
# 3
# 4
# 7
# 12
# 56
```

## License

MIT — see [LICENSE](LICENSE).
