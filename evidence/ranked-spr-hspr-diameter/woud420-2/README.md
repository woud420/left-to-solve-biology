# HSPR distances 17 and 19 on thirteen and fourteen leaves

These two labelled pairs have distances exceeding the proposed floor(3(n−2)/2), which gives 16 and 18 respectively. The interval [19,19] is the **distance of the fourteen-leaf pair**. The two results give lower bounds on the respective diameters. This concerns HSPR, with no rank swaps.

I built on the cherry contractions in [PR 57](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/57), the ordered search of [PR 232](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/232), the earlier thirteen-leaf distance 16 in [PR 242](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/242), and my [desk candidate #2145](https://github.com/woud420/left-to-solve-biology/tree/7d532cdb35a1086664c0ae1701d5d0b6830b0b8d/evidence/ranked-spr-hspr-diameter/woud420-1). I searched extensions of twelve-leaf pairs. For fourteen leaves I inserted a common two-leaf cluster at different early ranks and varied the edges supporting it. The verification below is independent of the search and all earlier numerical results.

## Witnesses

Read hexadecimal masks of leaf clusters in increasing order of internal rank. Bit j−1 stands for leaf j. At each step precisely two current clusters must form the displayed union. The routine parents converts these lists into parent ranks of the leaves followed by parent ranks of internal vertices in order, omitting the root.

    13 S   003 00c 030 043 180 600 643 1800 180c 1b0 1e4f 1fff
    13 T   044 600 1800 180 030 003 1b0 04c 603 184c 19fc 1fff

    14 S   003 00c 030 0c0 300 c00 cc0 3000 303 ccc 3303 3fcf 3fff
    14 T   3000 c00 300 00c 003 0c0 303 030 3030 cc0 ccc 3333 3fff

PATH and PATH14 in run.py give the full upper witnesses. Each move specifies the rank r, the cluster to cut, and the cluster at the bottom of the destination edge, all read in the tree just before the move. The replay routine checks every move on labelled vertices and compares the full final parent list to the target.

## Why the lower search suffices

Use the HSPR move characterization and nondecreasing-rank shortest-path theorem, Theorems 2 and 8 of [Collienne, Whidden and Gavryushkin](https://doi.org/10.1007/s11538-023-01244-2). The theorem is needed only to exclude shorter paths. The explicit upper witnesses can have decreasing ranks.

At rank r contract the already matched ranks below r. There are m=n−r+1 active leaves. A move keeps one child of the current lowest cherry at r and promotes the other, say i, to the old parent h of r. An outside active leaf j becomes the other child of r. Its old parent becomes the new h. These are exactly the nontrivial moves at this rank. There is no nontrivial move at the root. No higher move can subsequently change the children of r, so the cherry must match before we leave the rank.

Record the surviving leaves as pairs (target parent, current parent) sorted lexicographically. This multiset and h determine the state up to simultaneous relabelling at the current rank. In fact the higher internal parents are still their original values, since every move so far affected only its own internal parent and vertices below that rank. Pairing equal records between two states gives a bijection preserving both trees. All future moves translate under it. A contracted leaf can represent a labelled subtree of any shape, because later moves use it whole.

The fixed first coordinates are the sorted list q. Equal target parents occur at most twice. For a move choose a record i with current parent r and one j with current parent different from r. Skip only duplicate choices of equal records. The new triple of current parents at i, j and the vertex of rank r is (h,r,old parent of j). Sort the two-entry ties again. If the first two records both have current parent r the cherry matches. Remove those two records and insert the new active leaf (target parent of r,h). This is exactly contraction in both trees. The next rank uses its original internal parent.

For each rank we process total path lengths in increasing order, injecting the contracted starts at their actual costs and adding one for a move. The first occurrence of a state has least cost. Higher-cost repetitions have identical continuations. A match permits contraction immediately, including with zero moves, but we also keep exploring at the same rank after a match. Thus any number of moves at each rank is allowed. At three active leaves matching the cherry finishes the tree. If no match is possible within budget at some rank then no ordered path, hence no path, fits that budget.

## Pruning by parent discrepancies

For each surviving leaf whose current parent is less than its target, some future move must increase its parent. Even if the leaf is eventually contracted, its parent must first agree at contraction. Likewise each leaf with excess parent rank requires a decrease. A single HSPR move can increase the parent of at most one of these active leaves and decrease the parent of at most one. The third affected vertex is the internal vertex at the move rank, which is higher than every leaf active now. So each of the two counts separately is at most the remaining budget on a successful path.

In addition every differing parent pointer, including the internal vertices, must change before completion or contraction. One move changes at most three. The routine plausible applies these three necessary conditions to the number of moves still available. The fixed count includes exactly the internal ranks above r. The comparison at r uses the current h. This pruning needs no assumptions about future move choices.

## Integer representation and checks

A state packs the m current parent digits in target order, least significant first, with h in digit m. Each digit has four bits. There are at most 15 digits and all ranks are at most 13. Moving uses XOR to replace known digit values, and contraction shifts the suffix and inserts h at the target position. All intermediate words fit unsigned 64 bits. The comparison counters use signed bytes and are bounded by 26.

The sorting mask has a hex F in the lower position of each disjoint tie. In each such position order computes 16 + high − low with a private guard bit. It lies in [1,31] so no carry or borrow affects another pair. The guard survives exactly for high ≥ low. For the other pairs the XOR of the two digits is applied to both, exchanging them. The sorted sets and membership tests therefore use exact keys with no hash approximation.

Run python3 -I run.py with NumPy. The costs excluded are ≤16 for thirteen leaves and ≤18 for fourteen. The initial rank visits 4,896,720 and 19,572,040 distinct retained states respectively. Both searches run out of affordable matches at five active leaves. The exact labelled paths of lengths 17 and 19 give equality.
