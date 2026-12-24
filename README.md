[![make.fun · u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499](https://make.fun/badge/u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499.svg)](https://make.fun/bounty/u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499)
[![rank](https://make.fun/badge/u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499/benny77-ksm/makefun-set-cover-bryan-bce0e499/rank.svg)](https://make.fun/bounty/u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499)
[![reward](https://make.fun/badge/u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499/benny77-ksm/makefun-set-cover-bryan-bce0e499/reward.svg)](https://make.fun/bounty/u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499)

# Set Cover Blitz solver

Exact minimum set cover for a batch of instances (U <= 40 elements,
M <= 64 subsets per instance), written for speed in pure Python 3
(standard library only).

Reads the sole `/input/<id>.in` file (or `MAKEFUN_INPUT_DIR`) and writes
`/output/<id>.out` (or `MAKEFUN_OUTPUT_DIR`), one answer per instance:
the fewest subsets covering the universe, or -1 if impossible.

Method: elements renumbered rarest-first; iterative-deepening DFS from a
lower bound (largest-subset sizes and a packing bound) up to a greedy
upper bound. Branching picks the rarest uncovered element and partitions
covers by the first candidate subset used (sibling branches ban earlier
candidates). Nodes are pruned by a packing bound, by the sum of the d
largest current subset gains, and by a packing-plus-gains bound; gains
for all subsets are maintained in a SWAR counter (one byte per subset in
a single integer) updated incrementally along each branch.
