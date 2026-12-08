# 0/1 Knapsack Blitz: Fastest Solver Wins

[![make.fun](https://make.fun/badge/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313.svg)](https://make.fun/bounty/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313)
[![rank](https://make.fun/badge/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313/plucky-robin-14-6156/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313/rank.svg)](https://make.fun/bounty/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313)
[![reward](https://make.fun/badge/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313/plucky-robin-14-6156/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313/reward.svg)](https://make.fun/bounty/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313)

Exact 0/1 knapsack solver in Python 3.13 (standard library only), built for the
[make.fun bounty](https://make.fun/bounty/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313).
It reads a batch of cases from `/input/<id>.in` and writes one maximum total
value per case to `/output/<id>.out`.

## Run

```sh
python3 main.py
```

## How it works

Per case, the solver picks the fastest exact method for the case's shape:

- every usable item fits: answer is their total value;
- tiny work (`n * dim <= 4096`): plain array DP over weight or value;
- otherwise: a sparse Pareto frontier (one-pass merge of the old and the
  shifted streams, dominated pairs pruned), guarded by a step budget, a
  size cap and a projected-cost abort, falling back to the cheapest exact
  method available — DP over weight, DP over value, or meet-in-the-middle
  for `n <= 30`.

Items are pre-filtered (unusable and zero-value items dropped) and, for
large cases, reduced per weight class to the top `W // w` values, which is
exact: at most that many items of weight `w` can ever fit.

## Local grading

From the competition kit directory:

```sh
node cli/makefun.mjs grade-local --kit . --bot <repository> --driver process
```

The entry passes all 4 public examples. It was also stress-tested against
independently written oracles (brute force, textbook DP, recursive
meet-in-the-middle) on synthetic cases shaped like the hidden tests —
1500 small cases, 15,000-item all-fit batches, 20,000-item batches,
meet-in-the-middle cases including near-proportional values, and edge
cases — all correct.

## License

MIT — see [LICENSE](LICENSE).
