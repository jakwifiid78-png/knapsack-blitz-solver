# Knapsack Blitz Solver

[![make.fun](https://make.fun/badge/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313.svg)](https://make.fun/bounty/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313) [![Rank](https://make.fun/badge/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313/jakwifiid78-png/knapsack-blitz-solver/rank.svg)](https://make.fun/bounty/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313) [![Reward](https://make.fun/badge/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313/jakwifiid78-png/knapsack-blitz-solver/reward.svg)](https://make.fun/bounty/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313)

Exact 0/1 knapsack solver in pure Python (standard library only, no network),
built for the make.fun bounty
[u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313](https://make.fun/bounty/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313).

## Usage

```bash
python3 main.py < input.txt
```

Input format (stdin, whitespace-separated integers):

```
T
N W
weight value      <- N lines
...               <- T cases in total
```

Output: the maximum total value for each case, one per line.
A single case without the leading `T` is also accepted.

Example:

```
$ printf '3\n3 50\n10 60\n20 100\n30 120\n4 7\n1 1\n3 4\n4 5\n5 7\n0 10\n' | python3 main.py
220
9
0
```

## How it works

Every strategy is exact — the answer is never approximated. Per case the
solver tries, in order (a budgeted attempt that runs out only costs bounded
time before falling through to the next exact strategy):

| Step | Strategy |
|---|---|
| Tiny `N * W` or `N * sum(values)` | DP by capacity / by value (row updated with a list comprehension) |
| Large instances | Budgeted branch-and-bound: ratio order, fractional-knapsack (LP) upper bound via prefix sums + binary search, greedy incumbent |
| Moderate DP cost | DP by capacity / by value, whichever is cheaper |
| Frontier stays small | Work-budgeted sparse Pareto-frontier DP |
| `N <= 44`, huge `W` / values | Meet-in-the-middle with Pareto pruning + binary search |
| Last resort | Unbounded sparse DP (bounded frontier) or unbounded branch-and-bound |

Preprocessing: items that can never fit or never pay off are dropped,
zero-weight positive-value items are always taken, and weights are divided
by their gcd (capacity floored) before solving.

## License

SPDX-License-Identifier: MIT — see [LICENSE](LICENSE).
