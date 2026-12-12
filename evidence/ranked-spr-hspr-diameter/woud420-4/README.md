# RSPR distance 71 on 49 leaves and the asymptotic diameter

For RSPR, which permits both HSPR moves and swaps of consecutive nonadjacent ranks, I get

    lim Δ_RSPR(n)/n = 2.

More precisely, let F₁ = F₂ = 1 start the Fibonacci sequence. Define D(m) as the least d ≥ 2 with F_{d+1} ≥ m and L(m) = 2m − 2 − D(m). For n = 3m + b, m ≥ 2 and b in {0,1,2}, the construction below gives a labelled pair at **exact RSPR distance**

    (3−b)L(m) + bL(m+1).

This also equals the HSPR distance of this pair. The submitted [71,71] is the pair distance at n = 49, above floor(3(n−2)/2) = 70. The result gives a diameter lower bound. It does not give the exact diameter at 49.

The bound exceeds the proposed formula for every n ≥ 49. For 49 through 63 it is 2n−27. For n ≥ 64 put d = D(ceil(n/3)), so d ≥ 8 and n ≥ 3F_d + 1. Then n > 6d + 6, by F₈ = 21 and induction. The bound is at least 2n−6−3d, which suffices. Since D(m) = O(log m), this gives 2n−O(log n). Matching the lowest cherry in at most two HSPR moves and contracting it gives the upper bound 2(n−2).

## Three scores control swaps

Use rank as a fixed identifier of each internal vertex. For a function z assigning real positions to these identifiers and the leaves, score a tree by the number of edges with z(child) < z(parent). Ties are allowed.

At rank r an HSPR move promotes one child x to the old parent h of r, gives r a new child y in its place, and makes the previous parent k of y the new parent of r. The sibling of x stays attached to r. This is the move rule of [Collienne, Whidden and Gavryushkin](https://doi.org/10.1007/s11538-023-01244-2), Theorem 2. Define

    B(x,r,h) = [z(x)<z(r)] + [z(r)<z(h)] − [z(x)<z(h)].

Transitivity gives B in {0,1} even with ties. The score drop is B(x,r,h) − B(y,r,k), of magnitude at most one. A move at the root leaves the tree unchanged.

A rank swap exchanges the positions of two nonadjacent internal vertices while leaving the underlying tree fixed. If their positions coincide the score does not change. Otherwise the one moving to the right can gain at most two on its child edges and lose at most one on its parent edge. The one moving to the left can lose at most two on its child edges and gain at most one on its parent edge. The edges are distinct, so the absolute change is at most three.

Write I = n − r for the reverse index of an internal rank. For offsets s = 0, 1, 2 use three coordinate systems

    z_s(I) = fractional part of (floor((I−s)/3) α),

where α = (√5−1)/2. Leaf positions will be specified below. For consecutive I, exactly one of the three floors changes. Thus a rank swap changes at most one of the three scores. Their arithmetic mean changes by at most one on **every RSPR move**, regardless of the path order.

## One circular construction

On M leaves, label internal vertices by local reverse indices i = 1,…,M−1, starting at the root. The point for vertex i is the fractional part of iα on the circle. Each parent has two child slots per tree. An open vertex has an unfilled slot. Start with only the root. At each round place one new vertex in each gap between consecutive open vertices, using the open set at the beginning of the round. A gap runs clockwise from L to R. In the source the new vertex has parent R and in the target it has parent L. With only one open vertex, use the full circle as the gap.

Every open vertex acquires one child per tree, so the two lists of open vertices stay identical. A new internal vertex first becomes open at the next round. Create internal vertices in increasing index order until M−1, then use leaves for all remaining positions in that round and the next two rounds. For M = 2 there are just two leaf rounds. All parents have higher rank than their children. The total of 2M−2 child slots includes M−2 internal children and exactly M leaves.

### Why the required positions interlace

Before round h ≥ 1 while internal vertices remain to be created, the open vertices have consecutive indices F_h through F_{h+2}−1. Indeed the open set initially consists of the root. After an all-internal round the new vertices and those that were fresh at its start are open, including the initial root for the first round. Thus round h has F_{h+1} gaps and uses the next F_{h+1} consecutive indices, some possibly for leaves. The following elementary calculation shows they occupy the required gaps.

For k ≥ 2, F_k α − F_{k−1} = (−1)^{k−1} α^k by induction. If 1 ≤ j < F_k then the distance from jα to the nearest integer is at least α^{k−1}. For k = 2 the statement is empty and for k = 3 it holds at j = 1. For larger k use the inductive bound if j < F_{k−1}. Otherwise write j = F_{k−1}+u with 0 ≤ u < F_{k−2}. The case u = 0 follows from the identity. For u > 0 the reverse triangle inequality on the circle gives at least α^{k−3} − α^{k−1} = α^{k−2}.

The new points are exactly the old open points shifted around the circle by signed distance (−1)^h α^{h+1}. This is strictly smaller in magnitude than the distance between any two old open points. Hence exactly one new point lies in each gap, also true for a single old point. In the final two leaf rounds choose any distinct unused points inside the gaps.

### Score and path

A round of size a contributes a−1 to the source score minus the target score. Every gap except the one crossing the cut at zero gives one, and that last gap gives zero. This works for **any rotation** of the construction, including a cut at a point, using half-open coordinates. The sum over the rounds is therefore unchanged by rotation.

If all vertices created through round h were internal, their count including the root would be F_{h+3}−1. Thus the last round creating internal vertices has index D(M)−2 when M > 2. The next two rounds fill their remaining slots. Summing the contributions over D(M) rounds gives L(M).

Here is a matching path, proved by induction. For M = 2 the trees coincide. For M > 2 let v = M−1, the lowest internal vertex, inserted in gap L,R. Compared with the construction on M−1 leaves, v would have been a leaf with parent record (R,L). The earlier reverse indices and their positions are unchanged. The only subsequent change to the open lists is removal of v from the final two rounds, with an empty final round dropped.

In the penultimate round let L′ and R′ be its neighbours. At least one of L′ = L and R′ = R holds. For the first insertion the initial root remains open. Thereafter the previous round inserted a fresh vertex in every gap, so two older surviving vertices cannot be consecutive without a fresh one between them. A fresh endpoint still has one slot after the round creating v.

Let a,d be the penultimate-round leaves with records (v,L′), (R′,v). If v has other open vertices alongside it in the final round, let L″ and R″ be its neighbours then. Let c,b have records (v,L″), (R″,v). At v promote a and graft b, then promote c and graft d. The two cherries now agree. Contracting them replaces the four records by

    (R,L′), (R″,L″), (R′,L).

If v is alone in the final round, the last leaf is shared. Promote a and graft d. After contraction the replacements are (R,L′), (R′,L).

In either case the two outer records form the same multiset as (R,L), (R′,L′), because one endpoint agrees. The resulting pair is the smaller construction up to simultaneous leaf relabelling. Internal parents agree with that construction, and equal records can be matched by any bijection. Lift its path by expanding the contracted leaf. The number of rounds stays the same in the two-move case and drops by one in the one-move case, exactly the recurrence for L(M).

## Interleaving and the lower bound

Use three constructions indexed by t = 0,1,2, of sizes m + [t<b]. A local reverse index i has global reverse index I = 3i+t. These fill indices 3 through n−1. Join the roots at indices 3 and 4 under index 2, then join indices 2 and 5 under index 1, in both trees. Relative rank order within each component is preserved, so each component path lifts to HSPR moves in the full tree. The sum of the three lengths is an upper bound.

For offset s, the coordinate on component t is the fractional part of (i−[t<s])α. Give every leaf its component position rotated by the same amount −[t<s]α. Thus each component undergoes one common rotation. Its score difference stays L(M). Edges joining components cancel between the two trees. Every one of the three score differences therefore equals the path length, proving the RSPR lower bound as well.

## Finite certificate and checks

Run python3 -I run.py with NumPy. The program uses an exact rational rotation 832040/1346269 in its finite instances, with coordinates on a circle of length 4·1346269. It directly verifies that every gap receives exactly one new point and that the three coordinate systems act by the required common rotations. The last leaf rounds place points one and two units past the left endpoint. This finite calculation needs no estimate of the error in approximating α.

For every n from 6 through 400 it checks both binary histories, computes all three gaps, and constructs and replays the full labelled path. At n = 49 the component sizes are 17, 16, 16 and the distances are 25, 23, 23. The program prints the two increasing-rank cluster mask lists in hexadecimal, bit j−1 for leaf j, and all 71 moves as (rank, promoted child, new child). Positive identifiers denote ranks and 1−j denotes leaf j.

As a separate move check, the program enumerates all histories on two through seven leaves and uses full labelled breadth-first search from each source shape. Sorting source leaf parents selects the shapes. Targets keep all labels. This gives HSPR diameters 0, 1, 3, 4, 6, 7 and RSPR diameters 0, 1, 2, 4, 5, 7. At six and seven it also checks the summed scores across every edge of both graphs. All counts are exact integers, with at most 56,700 vertices in the signed 32-bit search arrays.

The single-component argument builds on [desk candidate #2309](https://github.com/woud420/left-to-solve-biology/tree/d65452a23c4fcebdfc4b3d60050ed8c6d96cbd58/evidence/ranked-spr-hspr-diameter/woud420-3). The rotation and the three staggered scores extend the result to rank swaps. Earlier finite RSPR results include [PR 125](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/125) and [PR 232](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/232).
