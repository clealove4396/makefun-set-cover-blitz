# Set Cover Blitz: Minimum Subsets in Least CPU

[![Competition](https://make.fun/badge/u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499.svg)](https://make.fun/c/u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499)
[![Rank](https://make.fun/badge/u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499/clealove4396/makefun-set-cover-blitz/rank.svg)](https://make.fun/c/u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499)
[![Reward](https://make.fun/badge/u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499/clealove4396/makefun-set-cover-blitz/reward.svg)](https://make.fun/c/u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499)

Entry for the make.fun competition
[Set Cover Blitz: Minimum Subsets in Least CPU](https://make.fun/c/u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499).

## Problem

Each test case gives a universe `{0, ..., U-1}` (`U <= 40`) and `M <= 64`
subsets of it. Print the minimum number of subsets whose union is the whole
universe, or `-1` when no selection of subsets covers it. A batch holds up
to `T <= 64` cases; the exact optimum is required and least CPU wins.

Input (stdin):

```
T
U M
k i1 i2 ... ik      (M subset lines per case)
...
```

Output: one integer per case, one per line.

Sample:

```
2
5 4
3 0 1 2
2 2 3
2 3 4
3 0 2 4
4 3
2 0 1
2 1 2
1 0
```

```
2
-1
```

## Solution

`main.py` — Python standard library only, no network.

- Subsets are bitmasks in a single Python int, so coverage tests and
  residual updates are single machine-level operations.
- A greedy cover gives an upper bound. A packing bound — a maximal set of
  elements no two of which share a subset, so each needs its own subset —
  combined with a ceiling bound (`ceil(uncovered / largest subset)`) gives
  a lower bound. When the bounds meet, the case is settled with no search.
- Otherwise the instance is reduced exactly: dominated subsets are dropped,
  dominated elements (covered whenever some other element is) are dropped,
  and essential subsets (the sole cover of some element) are forced in,
  repeating until nothing applies. Greedy completions seeded with each
  subset covering the rarest element, plus redundant-drop and 2-for-1
  exchanges, tighten the upper bound further.
- The remaining core is solved by branch-and-bound: branch on the uncovered
  element covered by the fewest subsets and try each subset covering it,
  pruning with the packing/ceiling bound (plus a transposition table of
  visited uncovered masks when subsets are small). Elements are relabelled
  rarest-first so the branching element and the packing order are both the
  lowest set bit.

## Run

```
python3 main.py < input.txt
```

## License

MIT — see [LICENSE](LICENSE).
