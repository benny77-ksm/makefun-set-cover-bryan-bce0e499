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

Method: dominated subsets dropped and essential subsets taken, elements
renumbered rarest-first. A greedy cover is tightened by a beam search
over uncovered-element masks (expanded by subsets covering the rarest
uncovered element), then an exact branch-and-bound below that bound
proves the minimum: branching on the rarest uncovered element with
sibling bans, pruned by a packing-plus-gains bound and by the sum of
the largest current subset gains. Gains for all subsets at once come
from SWAR popcounts in 64-bit slots of a single big integer.
