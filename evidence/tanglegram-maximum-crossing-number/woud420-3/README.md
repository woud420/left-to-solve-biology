# Improved tanglegrams with 13, 15, and 17 leaves

The checker verifies three explicit witnesses. Each value is the exact minimum crossing number of the corresponding witness, giving a lower bound on the maximum over all tanglegrams at that order.

| Leaves | Witness minimum | Previous desk lower bound |
|---:|---:|---:|
| 13 | 27 | 25 ([PR #115](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/115)) |
| 15 | 39 | 38 ([PR #118](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/118)) |
| 17 | 52 | 51 ([PR #119](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/119)) |

The interval in claim.json reports the exact value at order 17. The two smaller witnesses were also included in desk candidate #623. Layout and matching searches for orders 15 and 17 started from the respective preceding PRs. The verifier uses the final witnesses and requires no search heuristic.

## Exact replay

Each witness gives two rooted binary trees in nested-pair notation and a bijection of leaf labels. The checker relabels the second tree by the inverse matching and examines all binary child flips of the first tree.

With the first order fixed, partition the leaf pairs by their lowest common ancestor on the second tree. For one such ancestor with child leaf sets A and B, count the pairs (a,b) in A × B whose order in the first tree has b before a. A flip of this ancestor alone changes the contribution from x to |A||B| − x. The lowest-common-ancestor classes partition all pairs, so the choices on the second tree minimize independently. The minimum over the 2^(n−1) layouts of the first tree is the exact optimum.

The checker traverses the complete layout space with each tree as the first, and both minima must match. It also reconstructs a minimizing layout and checks its pairwise crossing count directly. All certificate arithmetic uses Python integers. Run python3 -I run.py. The final JSON reports [52,52].
