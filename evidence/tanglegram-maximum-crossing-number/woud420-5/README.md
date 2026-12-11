# The exact maximum crossing number on twelve leaves is 24

Theopavlove's witness has a minimum of 24 crossings. The checker proves that every twelve-leaf tanglegram has a layout with at most 24 crossings. Its final interval \([24,24]\) is therefore the exact maximum at this order. [Lower-bound witness, PR #11](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/11)

## Exhaustive reduction

Label the left leaves in a fixed traversal of each of the 451 unordered rooted binary shapes on twelve leaves. Relabel the right leaves to encode the matching. Every tanglegram has a representative among these pairs.

For each subset of right labels, split it into the root's two child sets. The child containing the least label identifies the unordered split uniquely. Enumerating the two child trees recursively gives each labelled right tree once. An independent recurrence counts these trees by the exact minimum crossings when the left order is the identity. The cost of each right split is the lesser of its two possible inversion counts. These contributions add because a pair of leaves has exactly one lowest common ancestor. The recurrence convolves the child score counts and shifts them by the root's cost. Its total is \(21!!=13{,}749{,}310{,}575\).

Every left shape admits the identity order. The exhaustive generator therefore needs to materialize only the 336,314,031 labelled right trees whose identity score exceeds 24. The recursive generator subtracts the root cost and the smaller child's score from the threshold before generating the larger child. A subset's local score distribution depends only on its order because sorted relabelling preserves inversions. The final tree count agrees with the independent distribution.

## Remaining layout checks

For each left root split, swapping its two children rotates the identity order. An eligible tree that attains the running bound at that rotation can be discarded for the entire corresponding group of left shapes. The checker also constructs a right order optimal against the left identity by choosing the best direction at each right split. With that right order fixed, it bounds the crossing count from the independently optimal flips of any left shape. A size-only bound on the child costs also allows one check to exclude a whole left root group.

When equal left subtrees can be swapped, the right-tree tags recording ancestor sizes permute with their labels. A lexicographically minimal tag sequence in each orbit passes all tested child comparisons. The remaining pairs are evaluated over the root-fixed left layouts. Simultaneously reversing both complete orders preserves crossings, so that enumeration suffices.

The source uses integers throughout. Run `python3 -I run.py` with NumPy. An optional order argument from eight through eleven runs one of the smaller controls. The checker independently recomputes the exact crossing minimum of the included twelve-leaf witness.
