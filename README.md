<!-- schedule: dev ends 2026-12-11T22:00Z (05:00 WIB 12 Des), final heat net-null cpu_us, paid Top 3 -->
# SWAR Value-Lane and Core-Fixed BnB Exact Knapsack v6

[![make.fun](https://make.fun/badge/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313.svg)](https://make.fun/bounty/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313)
[![rank](https://make.fun/badge/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313/hioraeriska/knapsack-blitz-v6/rank.svg)](https://make.fun/bounty/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313)
[![reward](https://make.fun/badge/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313/hioraeriska/knapsack-blitz-v6/reward.svg)](https://make.fun/bounty/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313)

Exact 0/1 knapsack solver in a single Python 3.13 stdlib file (`main.py`),
built for the make.fun Knapsack Blitz timing heat. It reads every
`/input/<id>.in` file and writes one optimal value per case to
`/output/<id>.out`, deterministically.

## Design

Dispatch is shape-aware, and every engine is exact:

- **SWAR value-lane DP** for small-`n` correlated cases (the meet-in-the-middle
  shape): one bigint holds `G - min_weight` per achievable value lane, with
  an invalid-lane marker strictly below every valid lane, so each item is a
  handful of C-level bigint operations instead of a 2^(n/2) enumeration.
- **Core-fixed branch and bound** for larger cases: ratio sort, LP break
  item, exact-integer reduced-cost fixing, greedy incumbents, and a Dantzig
  bound DFS on the remaining core with a node cap and exact fallbacks.
- **SWAR capacity-lane DP** for tiny cases, grouped small-capacity cases
  (bucket by weight, keep only the top `cap // w` values per weight), and
  small cores.
- **Packed Pareto meet-in-the-middle** as the exact fallback when the value
  sum is too large for value lanes.
- All-fit and sparse cases short-circuit through C-level slice sums and
  filtering; parsing is a single `map(int, data.split())` pass and the
  process fast-exits after writing outputs.

## Run

```bash
python3 main.py
```

Input and output directories default to `/input` and `/output` and can be
overridden with `MAKEFUN_INPUT_DIR` / `MAKEFUN_OUTPUT_DIR`.

## License

MIT — see `LICENSE`.
