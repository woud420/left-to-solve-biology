# Exact HSPR diameters at eleven and twelve leaves

I get **Δ(11) = 14** and **Δ(12) = 16**. The reported interval [16,16] is both the distance of the twelve-leaf pair below and the diameter at twelve. The proposed formula gives 15 there. These are HSPR results. Rank swaps are excluded.

The new step is an exhaustive, backwards enumeration of what a diameter-15 pair at eleven leaves would have to look like. It returns an empty set. The twelve-leaf witness then makes both bounds sharp.

[PR 57](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/57) gave the ten-leaf HSPR diameter and used the two-move cherry bound. [PR 232](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/232) exhibited distance 14 on eleven leaves and left the HSPR upper bound at 15. [PR 242](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/242) studies a thirteen-leaf example. This computation uses no earlier distance files or claims as inputs. The move characterization and ordered shortest path theorem are Theorems 2 and 8 of [Collienne, Whidden and Gavryushkin](https://doi.org/10.1007/s11538-023-01244-2).

## Base distances and symmetry

Represent a tree by the parent rank of every leaf and nonroot internal vertex. Append one internal vertex per rank by merging any unordered pair of currently active branches. This generates every labelled ranked history exactly once. At rank i choose one child a to promote and an edge from b to its parent that strictly spans i. Set the new parents of a, i and b to the old parent of i, the old parent of b, and i, respectively. These give all moves. Reinsertion above the root at the root rank cannot change the tree.

The program performs full breadth-first searches from all source shapes for n = 2 through 7. Leaf relabelling is an isometry, so sorting the leaf parents of the source chooses one representative per shape. All labelled targets remain in each search. This recovers diameters 0, 1, 3, 4, 6 and 7. In the final base search there are 56,700 trees and 61 source shapes.

To store a pair use internal parent lists p and q, and the sorted multiset M of ordered pairs of leaf parents, one record per label. This is a complete invariant under simultaneous relabelling. Equal multisets allow us to match labels record by record, and the internal parents are already fixed. All repeated entries in the distance table must agree. Each parent rank i is now coded by n−i, so after contracting a common lowest cherry the surviving codes stay unchanged. A record (x,y) is the byte 16x+y.

## Upper bound by extension

Write B(n) = 2n−7 for n ≥ 7. A rank-one move keeps one leaf of the cherry, promotes the other leaf to the cherry's old parent, and replaces it by an outside leaf. Thus two cherries can be aligned in zero, one or two moves according as their intersection has size two, one or zero. Contract a matching cherry to a leaf in both trees. Any path on the reduced trees lifts by expanding that leaf and increasing all move ranks by one. This proves Δ(n) ≤ Δ(n−1)+2 and hence Δ(n) ≤ B(n).

Keep a superset of the ordered pair orbits at distance B(n). At seven leaves take exactly the entries of distance 7. For an extremal pair at the next size the cherries must be disjoint. Moreover **every** two-move cherry alignment must contract to an extremal pair, since even one smaller distance would give a shorter path upstairs.

Let R denote the lowest cherry code, h and k the parents of the two cherries. The four special leaf records are (R,a), (R,c), (b,R), (d,R). Promote the first leaf while grafting the third, then promote the second while grafting the fourth. On contraction their replacement records are

    (h,a), (b,c), (d,k).

Permuting a,c and b,d independently gives four mandatory tests. To generate all possible extensions, select these three ordered records at three distinct indices in an orbit of the previous set, keep every other record, restore the four special leaves, and prepend h and k to the internal lists. One may require a ≤ c and d ≤ b since the two orders are independent and every contraction must occur. The routine extensions checks the other three contractions against the same previous set. Equal codes and repeated records cause no omission because indices, including equal-valued ones, are permuted.

### Additional certified shortcuts

For pruning only, short searches for a path costing at most B(n)−1. Every recursive call contracts an aligned cherry. It may also stop using the proven bound B or an exact seven-leaf distance. In addition to the minimal alignments it uses these legal detours.

* For a shared leaf, with other records (R,a), (b,R), promoting the unshared leaf and grafting the missing leaf gives (h,a), (b,k) at cost one. Alternatively promote the shared leaf, graft the missing leaf, then promote the unshared leaf and graft back the shared one. This gives (h,k), (b,a) at cost two.
* With disjoint cherries, choose any extra outside leaf (u,w). In the same order as above promote the first leaf, the second leaf and then the extra leaf, grafting the extra leaf, the third leaf and the fourth leaf respectively. This gives (h,a), (u,c), (b,w), (d,k) at cost three.

All other records are retained. If the cherries already coincide, simply contract them. Failure to find a shortcut keeps the pair. Completeness of this list of shortcuts is unnecessary for the upper bound.

| Leaves | After mandatory tests | After shortcuts |
| --- | ---: | ---: |
| 7 | 9,484 | 9,484 |
| 8 | 31,382 | 14,106 |
| 9 | 23,206 | 6,390 |
| 10 | 7,334 | 1,728 |
| 11 | 0 | 0 |

Thus no eleven-leaf pair reaches 15, and Δ(12) ≤ Δ(11)+2 ≤ 16.

## Sharpness

Here are the two trees, using increasing-rank cluster masks in hexadecimal. Bit j−1 denotes leaf j.

    S = 003 00c 030 0c0 300 0f0 c00 c0c 303 cfc fff
    T = c00 0c0 300 030 003 303 00c 0f0 0fc 3ff fff

By Theorem 8 there is a shortest path with nondecreasing move ranks. During its first rank block all source internal parents except h remain fixed. The full state at that level is therefore (h,M), with the fixed internal suffixes and target understood. The routine same_rank enumerates every choice of a source cherry leaf and every outside leaf. Sorting preserves all possible continuations because a relabelling carrying one joint multiset to another carries the move and both endpoints with it.

Before advancing to the next rank the cherry must agree with the target, since higher moves cannot change it. The search allows every number of moves at the current rank, including zero. It continues exploring even after a match. At a match it also contracts both cherries, replacing two (R,R) records by (h,k), and uses this as a start at the next level. A later path on the contracted tree lifts as before. Conversely any ordered shortest path projects under these contractions. Processing cost buckets in increasing order gives the least cost of every state reached, including starts of different costs. A repeated state at greater cost cannot help. The cap of 16 suffices by the proved upper bound.

At seven leaves the unrestricted exact remaining distance is added to each start cost. This permits every ordered shortest continuation and all the paths it counts are legal. The minimum is 16. The visited counts from twelve down to eight leaves are 2,040,210, 568,560, 170,568, 29,529 and 3,063. The last contraction gives 120 seven-leaf starts. This also forces Δ(11) ≥ 14.

A separate labelled search found this path from S to T. Each triple is a decimal rank, hexadecimal mask of the subtree pruned, and hexadecimal mask below the destination edge, all taken immediately before the move.

    (1,002,800) (1,800,400) (2,008,080) (2,080,040)
    (3,020,200) (3,200,100) (4,0c0,001) (4,001,010)
    (4,010,020) (5,300,008) (5,008,002) (5,002,001)
    (10,303,0f0) (8,004,030) (8,030,0c0) (7,008,004)

## Reproduction and arithmetic

Run python3 -I run.py with NumPy. All logic uses integer operations. The largest packed parent code fits in a byte and the census vertices and distances fit in signed 32 bits. No numerical tolerances, random sampling or external data enter the proof. A separate C++ search using literal rank-one moves matched the full sets retained at sizes 7 through 11. Reversing the two trees also reproduced distance 16.
