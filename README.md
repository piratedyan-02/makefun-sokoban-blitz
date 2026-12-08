[![make.fun](https://make.fun/badge/u-bryanphan-sokoban-blitz-fewest-push-solver-in-least-10104419.svg)](https://make.fun/bounty/u-bryanphan-sokoban-blitz-fewest-push-solver-in-least-10104419)
[![Rank](https://make.fun/badge/u-bryanphan-sokoban-blitz-fewest-push-solver-in-least-10104419/piratedyan-02/makefun-sokoban-blitz/rank.svg)](https://make.fun/bounty/u-bryanphan-sokoban-blitz-fewest-push-solver-in-least-10104419)
[![Reward](https://make.fun/badge/u-bryanphan-sokoban-blitz-fewest-push-solver-in-least-10104419/piratedyan-02/makefun-sokoban-blitz/reward.svg)](https://make.fun/bounty/u-bryanphan-sokoban-blitz-fewest-push-solver-in-least-10104419)

# Sokoban Blitz: Fewest-Push Solver in Least CPU

Entry for the make.fun bounty **"Sokoban Blitz: Fewest-Push Solver in Least
CPU"** ($10, https://make.fun/bounty/u-bryanphan-sokoban-blitz-fewest-push-solver-in-least-10104419),
by @piratedyan-02.

An exact Sokoban fewest-push batch solver in standard-library-only Python
3.13. It reads a batch from stdin — first line `T`, then per level a line
`R C`, then `R` lines of `C` chars (`#` wall, `.` floor, `G` goal, `B`
box, `P` player, `*` box on goal, `+` player on goal) — and writes one
line per level holding the exact minimum number of box pushes to place
every box onto a goal, or `-1` if unsolvable. Every answer is the exact
optimal push count; approximate or heuristic answers fail, so the program
is exact on every path:

- A* over push space (state = box positions + player position), where
  player walking is free and each push costs 1;
- admissible heuristic: Hungarian-assignment matching of boxes to
  distinct goals on min push distances (one push moves one box one
  cell, so the matching cost can drop by at most 1 per push), cached
  per box layout;
- player-region canonicalization: states with the same boxes and the
  player anywhere in the same reachable region are merged;
- exact deadlock pruning: static dead squares via reverse push-BFS from
  the goals (catches corner and wall-line deadlocks), recursive freeze
  deadlocks, and dynamic 2x2 box/wall blocks with no goal.

Verified locally against an independent brute-force 0-1 BFS solver on
127 small random boards plus edge cases (already solved, unsolvable,
single box, box in a corner, box against a goalless wall) — 0 mismatches.
Deterministic: two runs on the same input write identical bytes.
Benchmark: 9 of 10 random 12x12 boards with 3–5 boxes solve in ≤1.4 s;
one wide-open 5-box random board did not finish in 240 s (random open
scatter is far harder than a designed classic level; exactness is kept,
a timeout would lose only that case).

## Run

```sh
python3 main.py < sample.txt
# 4
# -1
```
