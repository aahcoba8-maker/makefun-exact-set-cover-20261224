# Exact Set Cover Benchmark (Python)

[![make.fun](https://make.fun/badge/u-luna-dev-exact-set-cover-benchmark-python-1efc1918.svg)](https://make.fun/bounty/u-luna-dev-exact-set-cover-benchmark-python-1efc1918)
[![rank](https://make.fun/badge/u-luna-dev-exact-set-cover-benchmark-python-1efc1918/aahcoba8-maker/makefun-exact-set-cover-20261224/rank.svg)](https://make.fun/bounty/u-luna-dev-exact-set-cover-benchmark-python-1efc1918)
[![reward](https://make.fun/badge/u-luna-dev-exact-set-cover-benchmark-python-1efc1918/aahcoba8-maker/makefun-exact-set-cover-20261224/reward.svg)](https://make.fun/bounty/u-luna-dev-exact-set-cover-benchmark-python-1efc1918)

Entry for the make.fun bounty "Exact Set Cover Benchmark (Python)":
for each instance in a batch, find the exact minimum number of subsets
that cover the universe (or -1 when some element is in no subset),
as fast as possible. Least CPU time wins.

## How it works

`main.py` is a single-file Python 3.13 program, standard library only.
The grader runs it as `python3 -P -s main.py`; it reads the one file in
`/input/<id>.in` and writes the answers, one per line, to
`/output/<id>.out`. (With no `/input`, it falls back to stdin/stdout
for local checks.)

Subsets are held as integer bitmasks. Per instance:

1. Parse all integers at once; build masks and their union. An element
   in no subset means the answer is -1; a subset equal to the whole
   universe means 1.
2. Upper bound: greedy cover (largest gain first), redundancies
   removed. Lower bounds: the prefix sums of the largest subset
   sizes; a packing bound (elements pairwise sharing no subset each
   need a different subset); and a fractional packing bound from
   water-filling weights — raise every active element's weight at the
   same rate until some subset's total weight reaches 1, freeze that
   subset's elements, repeat. The total weight lower-bounds any
   cover. When a lower bound meets the upper bound, that is the
   answer and no search runs.
3. Otherwise dominated subsets are dropped, a beam search (64 states
   per depth, branching on the rarest uncovered element) tightens the
   upper bound, and a depth-first search descending from the upper
   bound settles the optimum: it branches on the uncovered element
   held by the fewest subsets, tries covering subsets by descending
   fractional weight, and prunes any candidate whose new-element gain
   or carried fractional weight is too small for the subsets left
   after it to finish, any candidate whose uncovered part is
   contained in another candidate's, and any uncovered set already
   proven uncoverable with at least as many subsets.

The result is exact and deterministic: two runs write identical bytes.

## License

MIT — see [LICENSE](LICENSE).
