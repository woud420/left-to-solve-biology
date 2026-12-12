# Exact HSPR diameter 18 at thirteen leaves and a sharp asymptotic constant

Let F₁ = F₂ = 1 be the start of the Fibonacci sequence and let D(n) be the least d ≥ 2 with F_{d+1} ≥ n. For every n ≥ 2 I construct two labelled ranked trees at **exact HSPR distance 2n − 2 − D(n)**. Consequently

    2n − 2 − D(n) ≤ Δ(n) ≤ 2n − 4,     lim Δ(n)/n = 2.

The upper estimate follows by matching and contracting the rank-one cherry for at most two moves per step. The lower estimate exceeds floor(3(n−2)/2) for **every n ≥ 11**. Indeed D = 6 for 11 ≤ n ≤ 13. For D ≥ 7 we have F_D ≥ 2D − 1 by induction, hence n ≥ 2D. Fibonacci growth gives D(n) = O(log n).

The submitted interval [18,18] is the exact distance of the thirteen-leaf pair and **the exact diameter at thirteen**. A separate finite upper bound below makes the latter assertion possible. For general n only the displayed bounds on the diameter are claimed. All results here concern HSPR without rank swaps.

## A score that changes by at most one per move

Give each vertex an identifier independent of the tree. An internal vertex has its positive rank, and leaf j has identifier 1−j. Fix an auxiliary linear order on all identifiers. Write [u<v] for the indicator of precedence in that order. Score a tree by counting its edges on which the child precedes the parent.

At rank r a move promotes a child x to the old parent h of r, makes y the other child of r in place of x, and gives r the old parent k of y. The sibling of x stays attached to r. This is exactly the cut and reattachment rule, with y below and k above the rank being moved. A move at the root cannot change the tree.

Define B(x,r,h) = [x<r] + [r<h] − [x<h]. Transitivity in a linear order gives B in {0,1}. The score drop of the move is

    B(x,r,h) − B(y,r,k).

Thus the difference of endpoint scores is a lower bound on distance. It applies to every labelled path in any rank order.

## Constructing the pair

Put the root first on a circle and use the clockwise order starting at the root as the auxiliary linear order. A vertex with unfilled child slots is open. In each round take the cyclic list of all currently open vertices. Insert one new vertex in each gap between consecutive open vertices L and R, placing it just after L. Give it parent R in the source and L in the target. With one open vertex both parents are the same. Every open vertex receives one child in each tree, so it closes after two such rounds. New internal vertices first become available in the following round.

Create the internal vertices in descending rank order, starting at the root n−1. As soon as they are exhausted create leaves in label order, even in the middle of a round. Stop when no slots remain. The parents always have higher rank. The n−1 internal vertices supply 2n−2 slots, of which n−2 take internal children, leaving exactly n leaves.

For a round with m open vertices, each of the first m−1 gaps contributes one to the score difference and the last contributes zero, since its right endpoint is the root or is earlier in the linear order. More precisely, in the wraparound gap the new vertex follows the last open vertex and therefore both endpoints, even when the root has closed. Later insertions preserve all these comparisons. Each round contributes its size minus one.

If every new vertex is internal, the numbers of open vertices before successive rounds are 1, 2, 3, 5, 8, … . The new vertices and those created one round earlier are precisely the open ones. With the initial root counted, after h such rounds the total is F_{h+3} − 1. For n > 2 the final round that creates internal vertices is therefore h = D(n) − 2. That round may be partial in internal vertices, with leaves filling its other gaps. Exactly two rounds of leaves follow, since every last internal vertex needs two children. For n = 2 the root alone takes two rounds. Summing round contributions gives the stated lower bound.

## Matching the bound for this family

Write P and Q for the source and target parents. A leaf record is (P,Q). A multiset of leaf records together with both lists of internal parents determines the ordered pair up to simultaneous relabelling. Equal records can be paired arbitrarily because the same bijection then respects both parent maps. After a common rank-one cherry is contracted to a new leaf, any path on the smaller pair lifts by expanding that leaf and incrementing every move rank.

Consider n > 2. The last internal vertex is rank 1, inserted into a gap L,R. Its parents are (R,L). Compare with the construction on n−1 leaves, shifting the surviving internal ranks by one. There rank 1's place in the circle would instead be occupied by a leaf with record (R,L). All earlier rounds agree up to identifiers. The only later difference is the disappearance of this vertex from the next two lists of open vertices.

At least one of L,R remains open in the penultimate round. For the first insertion the root has two slots. Thereafter each gap between consecutive older open vertices received a fresh vertex in the previous round, so no two surviving older open vertices can be consecutive without a fresh one between them. Each fresh vertex is still open after receiving one child.

Denote the neighbours of rank 1 among the penultimate open vertices by L′ and R′, with L′ = L or R′ = R by the preceding argument. The two leaves a,d next to rank 1 in that round have records (1,L′) and (R′,1). In the last round, if there are other open vertices, write L″ and R″ for the neighbours of rank 1. The corresponding leaves c,b have records (1,L″) and (R″,1).

* Promote a and graft b, then promote c and graft d, both at rank 1. The cherries now agree. After contraction the three replacement records are (R,L′), (R″,L″), (R′,L).
* If rank 1 is alone in the last round, its last leaf is shared. Just promote a and graft d. After contraction the replacements are (R,L′) and (R′,L).

Since L′ = L or R′ = R, the first and last records in either case form the same multiset as (R,L) and (R′,L′). This gives exactly the smaller construction, with each affected circular gap restored. When the last round becomes empty, it drops out. In the first case the number of rounds stays unchanged. In the second it decreases by one. The displayed score difference therefore increases by two or one respectively from n−1 to n. Induction from n = 2 proves equality of the pair distance with the lower bound.

## Thirteen-leaf witness

The following are increasing-rank cluster masks in hexadecimal, with bit j−1 denoting leaf j.

    S   0840 0410 0208 0102 1080 0430 0106 1081 030e 0c70 1cf1 1fff
    T   1080 0820 0410 0204 0101 10c0 0418 0206 18e0 0307 1cf8 1fff

The auxiliary order is 12, 10, 5, −8, 0, 8, −1, 4, −9, −2, 11, 7, −3, 3, −10, −4, 9, 2, −11, −5, 6, −6, 1, −12, −7. The score gap is 18. The program prints all 18 moves as triples (rank, promoted child, new child) in the identifier convention above.

## Global upper bound at thirteen

The earlier [desk candidate #2145](https://github.com/woud420/left-to-solve-biology/tree/7d532cdb35a1086664c0ae1701d5d0b6830b0b8d/evidence/ranked-spr-hspr-diameter/woud420-1) established Δ(11) ≤ 14. This program includes its upper-bound calculation so that no earlier result file is needed. The two-move contraction twice then gives Δ(13) ≤ 18.

The program first generates every ranked history for two through seven leaves by merging two active branches at each rank. For each source shape it performs full labelled breadth-first search with the moves above. Sorting the source leaf parents chooses a representative of each shape, while keeping all labelled targets. This gives diameters 0, 1, 3, 4, 6, 7. At seven there are 56,700 trees and 61 source shapes. The table stores distances by joint leaf records and internal parents, checking equality for repeated keys. For this calculation a parent rank i is coded by n−i, so surviving codes are invariant under contraction. A leaf record (x,y) is the byte 16x+y.

For n ≥ 7 set A(n) = 2n−7. This is an upper bound by the seven-leaf census and repeated cherry contraction. To reach A(n), a pair must have disjoint lowest cherries and every two-move alignment must contract to a pair reaching A(n−1). Otherwise a shorter path lifts. Keep a superset of such pairs. If the four special records are (r,a), (r,c), (b,r), (d,r), where r is the lowest cherry code and h,k are the parents of the two cherries, aligning in the indicated orders produces

    (h,a), (b,c), (d,k).

The routine extensions reverses this operation on three distinct records of a retained smaller pair and checks the other three orders of promotion and grafting. The two pairwise sort restrictions merely choose one of the four mandatory orders. Repeated values are allowed at distinct indices.

The routine short may discard a pair only by exhibiting an affordable route, using the census, the bound A, or explicit alignments followed by recursion. Besides the preceding two-move alignments it permits the following routes.

* With identical cherries contract at cost zero.
* With a common leaf and other records (r,a), (b,r), promote the unshared leaf and graft the missing one to give (h,a), (b,k) at cost one. Alternatively promote the shared leaf and graft the missing leaf, then promote the unshared leaf and graft the shared leaf back to give (h,k), (b,a) at cost two.
* With disjoint cherries take an additional leaf (u,w). Promote the two source children and then that leaf, grafting it first and then the two target children. This gives (h,a), (u,c), (b,w), (d,k) at cost three.

These routes need only suffice for elimination. Starting from 9,484 extremal ordered pair orbits at seven leaves, the numbers surviving at eight through eleven are 14,106, 6,390, 1,728 and zero. This excludes distance 15 at eleven.

## Verification and credit

Run python3 -I run.py with NumPy. For every n from 2 through 233 it reconstructs the pair and order, verifies every binary merge, matches the contraction to the preceding pair, and replays a labelled path against both parent lists. The score proof handles the infinite family. No exhaustive large-graph traversal is required. All counts and comparisons are exact. The census fits signed 32-bit indices and distances, and its packed parent codes fit in bytes.

The HSPR moves follow [Collienne, Whidden and Gavryushkin](https://doi.org/10.1007/s11538-023-01244-2). The computation builds on the cherry bound in [PR 57](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/57) and the upper argument in #2145. The earlier thirteen-leaf examples in [PR 242](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/242) and [desk candidate #2248](https://github.com/woud420/left-to-solve-biology/tree/ff9addb94fd930e0b492c6fafd279c613da865e3/evidence/ranked-spr-hspr-diameter/woud420-2) have distances 16 and 17. The circular construction and the ascent argument above give the new distance 18.
