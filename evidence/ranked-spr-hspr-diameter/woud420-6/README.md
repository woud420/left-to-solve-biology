# Exact RSPR diameters on 12 and 13 leaves and a general upper bound

I obtain **Δ_RSPR(12) = 16** and **Δ_RSPR(13) = 18**. The proposed formula gives 15 and 16. The interval [18,18] is the exact distance of the labelled pair below in both RSPR and HSPR. It also gives the diameter of each graph at 13.

A separate family with a caterpillar source beats the formula for every n ≥ 11 in both graphs. For arbitrary n, a directed graph on the lower internal ranks gives a new upper bound of **2n − Ω((log n)^(1/4))** in both spaces. This argument is separate from the exact computation.

## Witness and path

Use leaf identifier j−1 for label j and internal identifier n+i−1 for rank i. The two histories are the following lists of clusters in increasing rank order, with hexadecimal bit j−1 representing leaf j.

    S   0003 000c 001c 003c 007c 007f 00ff 01ff 03ff 07ff 0fff 1fff
    T   1400 0900 0220 0041 1402 0084 0908 0230 1443 098c 1673 1fff

The program checks that each merge uses precisely two active clusters. Write p for the parent map. Each triple (r,x,y) in PATH names three vertices by identifier. The move cuts the sibling of x at r, promotes x to h = p(r), then attaches the cut subtree as sibling of y at rank vertex r. With k = p(y), the new parents of x,r,y are h,k,r respectively. Testing x,y < r and p(x) = r < p(y) gives exactly the choices of a child to promote and an outside edge spanning the rank. This is the HSPR move of [Collienne, Whidden and Gavryushkin, Theorem 2](https://pmc.ncbi.nlm.nih.gov/articles/PMC10830682/). The root admits no nontrivial move. The program replays 18 legal HSPR moves on the full labelled source and checks equality to the target.

## Excluding shorter RSPR paths

RSPR also permits swapping consecutive internal ranks when their vertices are nonadjacent. The hypotheses for [Theorems 10 and 8 of Collienne, Whidden and Gavryushkin](https://pmc.ncbi.nlm.nih.gov/articles/PMC10830682/) hold here. Both histories describe rooted binary trees with the same labelled leaf set, all leaves at rank zero and distinct internal ranks 1 through n−1 increasing towards the root. The two move types are exactly those just described. By Theorem 10 some shortest RSPR path performs all swaps first. Its remaining HSPR suffix is shortest between its endpoints and can be chosen in nondecreasing rank order by Theorem 8.

First use breadth-first search from S with swaps only. At consecutive identifiers r,r+1 a swap is legal exactly when p(r) differs from r+1. Interchange their identifiers both as parents and as children. There are five reachable rankings, one at each swap distance from zero through four. In fact the cherry with mask 0003 can occur in any of the five positions among the four lower merges forming 007c. All higher merges form a fixed chain.

For each ranking at distance d, exclude any ordered HSPR path of length at most 17−d. Using the minimum d leaves every possible continuation enough budget.

### A lower bound within each HSPR search

For an auxiliary total order z of the identifiers, let C(a,b) indicate that a precedes b. Score a tree by summing C(child,parent) over all its edges. By transitivity

    B(x,r,h) = C(x,r) + C(r,h) − C(x,h)

is zero or one. The score drop of the move above is B(x,r,h) − B(y,r,k), at most one. Therefore the current score minus the target score is a lower bound on the remaining HSPR distance.

Write u for the current parent map, q for the target, and r for the current move vertex. Earlier vertices already have their target children, since later moves cannot change them. Thus for x < r either u(x) = q(x) or both parents are at least r. Fix any auxiliary order of the internal vertices and retain the relative order of vertices at or above r. Insert each x < r with unequal parents immediately after its target parent, breaking ties arbitrarily. Vertices with equal parents can go anywhere. This gives a single valid order whose gap is

    sum over x < r of C(q(x),u(x))
      + sum over r ≤ x < root of (C(x,u(x)) − C(x,q(x))).

All comparisons here are between internal vertices. The lower bound applies independently at every state.

I use three auxiliary orders on the internal identifiers. The program checks each permutation and recomputes all three gaps directly as needed.

    24 22 18 19 14 23 20 15 21 16 17 13
    24 14 22 18 19 13 23 20 15 21 16 17
    24 14 22 23 20 15 21 16 17 18 19 13

### Complete search

The state consists of r and the full labelled parent tuple. A state exceeding its budget by the score test is discarded. At every other state with positive budget, generate all legal HSPR moves at r at cost one. When the children at r already match, also allow advancing to r+1 at zero cost, including when the budget is exhausted. The moves at r remain available after a match. This covers ranks with repeated moves as well as skipped ranks.

Zero-cost advances go to the front of a deque and unit-cost moves to the back. Inductively the deque contains the current minimum cost followed by at most the next cost, so the first removal of an identical state gives it the largest available budget. Duplicate states can be discarded within a ranking. A path to the target could advance through all matching ranks for free with gap zero. The program checks that no search reaches the root. Across all rankings it tests 5,874 distinct states, counting separately in each search. The numbers retained at ranks one through four are

    214    216    80    12

and no state survives at rank five. This proves the lower bound of 18 in RSPR, hence also in HSPR.

## Finite diameter upper bounds

The earlier [desk candidate #2145](https://github.com/woud420/left-to-solve-biology/tree/7d532cdb35a1086664c0ae1701d5d0b6830b0b8d/evidence/ranked-spr-hspr-diameter/woud420-1) established Δ_HSPR(11) ≤ 14. This program includes its upper-bound calculation so that no earlier result file is needed. Any two lowest cherries can be aligned in at most two moves. Contract the matching cherry in both trees. A path on the smaller pair lifts by expanding that leaf and increasing all move ranks by one. This proves Δ(n+1) ≤ Δ(n)+2. This works for both graphs since consecutive legal rank swaps lift as well. All HSPR edges belong to RSPR. Consequently the following chain forces equality everywhere.

    18 ≤ Δ_RSPR(13) ≤ Δ_RSPR(12)+2 ≤ Δ_RSPR(11)+4 ≤ Δ_HSPR(11)+4 ≤ 18.

The same argument gives the HSPR diameters at 12 and 13. The rest of this finite upper calculation concerns HSPR unless specified.

The program first generates every ranked history for two through seven leaves by merging two active branches at each rank. For each source shape it performs full labelled breadth-first search with HSPR moves. Sorting the source leaf parents chooses a representative of each shape, while keeping all labelled targets. This gives diameters 0, 1, 3, 4, 6, 7. At seven there are 56,700 trees and 61 source shapes. The table stores distances by joint leaf records and internal parents, checking equality for repeated keys. For this calculation a parent rank i is coded by n−i, so surviving codes are invariant under contraction. A leaf record (x,y) is the byte 16x+y.

For n ≥ 7 set A(n) = 2n−7. This is an upper bound by the seven-leaf census and repeated cherry contraction. For n ≥ 8, to reach A(n) a pair must have disjoint lowest cherries and every two-move alignment must contract to a pair reaching A(n−1). Otherwise a shorter path lifts. Keep a superset of such pairs. If the four special records are (r,a), (r,c), (b,r), (d,r), where r is the lowest cherry code and h,k are the parents of the two cherries, aligning in the indicated orders produces

    (h,a), (b,c), (d,k).

The routine extensions reverses this operation on three distinct records of a retained smaller pair and checks the other three orders of promotion and grafting. The two pairwise sort restrictions merely choose one of the four mandatory orders. Repeated values are allowed at distinct indices.

The routine short may discard a pair only by exhibiting an affordable route, using the census, the bound A, or explicit alignments followed by recursion. Besides the preceding two-move alignments it permits the following routes.

* With identical cherries contract at cost zero.
* With a common leaf and other records (r,a), (b,r), promote the unshared leaf and graft the missing one to give (h,a), (b,k) at cost one. Alternatively promote the shared leaf and graft the missing leaf, then promote the unshared leaf and graft the shared leaf back to give (h,k), (b,a) at cost two.
* With disjoint cherries take an additional leaf (u,w). Promote the two source children and then that leaf, grafting it first and then the two target children. This gives (h,a), (u,c), (b,w), (d,k) at cost three.

These routes need only suffice for elimination. Starting from 9,484 extremal ordered pair orbits at seven leaves, the numbers surviving at eight through eleven are 14,106, 6,390, 1,728 and zero. This excludes distance 15 at eleven. For the general bound below, a second six-leaf census with rank swaps added gives Δ_RSPR(6) = 5.

## Caterpillars beat the proposed formula for every n ≥ 11

Here is an independent family requiring no path search. Write N = n−1, let k be least with k(k+1)/2 ≥ N, and set s = N−k(k−1)/2. For both graphs I obtain

    Δ(n) ≥ 2n−4−k + [s = 1].

In particular the lower bounds for n = 11 through 17 are 14, 16, 17, 19, 21, 23, 25. All exceed the proposed formula. For k ≥ 6 we have n ≥ k(k−1)/2+2 > 2k+2, which proves the strict inequality from the general bound. The exact 13-leaf result above is one better than this construction.

Use reverse indices i = n−rank on internal vertices, starting with 1 at the root and ending with N at the lowest internal vertex. In the source, every internal vertex after the root has parent i−1. The source is a caterpillar. No initial rank swap is legal, since every two consecutive internal vertices are adjacent. Thus Theorem 10 gives equality of the two distances from this source to any target. The ascent score directly bounds both distances here.

Arrange the reverse indices in successive rows j = 1,…,k. Row j has columns t = j,j−1,…,1 in that order. Stop upon placing N, so the last row ends at column h = k+1−s. The auxiliary order of internal vertices is increasing lexicographic order of (t,j). The target parent of (t,j) for j > 1 is

    (min(t,j−1), j−1).

That parent exists and is earlier in reverse indexing. It has at most two children, since only the highest column of a row can receive two children from the next row. In the source each within-row internal edge scores one and each row break scores zero. In the target every internal edge scores zero. This gives an internal score gap of N−k.

### Attaching the leaves

Let P(v) and Q(v) count the unfilled child slots of v in source and target. Each list of slots has n entries because N−1 of the 2N child slots are already used. Read both lists in decreasing auxiliary order, with repetitions. Write P[i] and Q[i] for their entries, numbered from one. Set d = 2 when s = 1 and d = 3 otherwise. I claim that for every vertex v

    |{i : Q[i] ≥ v}| − |{i : P[i] > v}| ≤ d,

where both comparisons use the auxiliary order. Indeed this difference is the running sum of Q−P strictly before v in the descending scan, plus Q(v). The following verifies it column by column.

* Every source slot count is one except P((h,k)) = 2. In rows j ≤ k−2 the target has zero slots at t = j and one elsewhere. The final row has two target slots per vertex.
* If s = 1, the final vertex has two slots on each side. Row k−1 has one target slot in column k−1 and two in every lower column. Each column t ≤ k−2 therefore adds +1 to the running sum at row k−1 and −1 at row t. The sum starts and ends each column at zero. A vertex with Q = 2 is encountered with sum zero, and all others with sum at most one.
* If s ≥ 2, row k−1 has zero target slots at k−1, one at h ≤ t < k−1 and two at t < h. Column k adds +1. Each column k > t > h adds +1 at row k then −1 at row t. Column h has equal counts at row k and subtracts one at row h. Each column t < h adds +1 at row k−1 and −1 at row t. Thus the running sum is at most two, and at most one before any vertex with Q = 2.

If Q[i+d] were at least P[i], at v = P[i] the displayed difference would be at least i+d−(i−1) = d+1. Thus Q[i+d] precedes P[i] for 1 ≤ i ≤ n−d. Give leaf i these two parents P[i] and Q[i+d], taking indices cyclically for the last d leaves. Insert each leaf immediately before its source parent in the auxiliary order, breaking ties by label. Every source leaf edge scores one. At least the first n−d target leaf edges score zero. Adding the internal gap gives

    (N−k) + (n−d) = 2n−1−k−d,

as claimed. The program verifies both binary trees and the full auxiliary score for every n from 11 through 500. The proof holds for all n ≥ 11.

## General upper bounds from a directed graph

Both diameters satisfy the following bounds. Write Δ for either diameter.

    Δ(n) ≤ 2(n−c) − 1 + Δ(c)      for c ≥ 2 and n > 2^(c−1).
    Δ(n) ≤ 2(n−c) − 2 + Δ(c)      for c ≥ 2 and n > 2^(c+2).
    Δ(n) ≤ 2n − Ω((log n)^(1/4))   as n tends to infinity.

The first inequality is elementary. The second gives **Δ(n) ≤ 2n−9** for HSPR from n = 513 onwards and RSPR from n = 257 onwards. The last uses a recent theorem about directed cycles. The finite diameter calculation above is independent of these bounds.

### Encoding the low ranks

Take a source S and a target T on n leaves. Keep the n−c lowest internal ranks and call the remaining c−1 ranks high. Each tree has c branches descending from high vertices to low vertices or leaves. Indeed the high vertices form a connected rooted tree with c−2 internal edges and 2(c−1) child slots.

Construct a directed graph with c inputs and c outputs.

* For each low rank i use a source vertex Sᵢ and a target vertex Tᵢ. Place one arc Tᵢ → Sᵢ called its cross arc.
* Direct source edges down the tree and target edges up. Join the two copies of each leaf, suppressing the leaf to form a single arc from its source parent to its target parent.
* Omit all high-to-high tree edges. Each remaining arc with a high source endpoint starts at one of the input ports. Analogously a high target endpoint gives an output port. An arc may go directly from input to output.

Each port is used once. Parallel arcs are distinct. Each internal vertex has two incoming and two outgoing arcs. Write ν for the maximum number of arc-disjoint directed cycles, with each cycle simple.

### Each packed cycle saves a move

Align the lowest cherry, contract it and repeat until c leaves remain. We can do this with at most 2(n−c)−ν HSPR moves.

To prove it, pair incoming and outgoing arcs bijectively at each vertex. This decomposes the arcs into input-to-output walks and closed trails. The maximum possible number of closed trails is ν. Indeed closed trails contain directed cycles, and conversely any packing prescribes compatible local pairings that can be completed arbitrarily.

Consider the lowest rank r at one step. Let h and k denote its source and target parents, using individual ports as needed for high endpoints. Write (u,v) for a leaf with source parent u and target parent v. Suppressing Sᵣ,Tᵣ by their chosen pairings means following paths straight through these vertices. Count separately any closed trail entirely removed at this step. All other closed trails remain closed on the remaining arcs.

* **Disjoint cherries.** The four special records are (r,a), (r,d), (b,r), (e,r). Each pairing of the two vertices gives an ordering of the two source and two target children. For the order shown, the arc arriving from h leaves towards a. The arc arriving from b uses the cross arc and leaves towards d. The arc from e continues towards k. Promote the two source children in this order, grafting the two target children in their indicated order. The contraction gives exactly (h,a), (b,d), (e,k). No closed trail lies entirely in the removed pair. Hence two moves preserve at least ν closed trails when starting from maximizing pairings.
* **One shared leaf.** The special records are (r,r), (r,a), (b,r). The shared leaf and cross arc can form an isolated two-arc cycle. Promote the unshared source child and graft the missing target child in one move. Contraction gives (h,a), (b,k), the two bypasses corresponding to this isolated cycle. To see why the remaining graph has at least ν−1 cycles in a packing, start with maximizing pairings. If they already give these bypasses, at most the isolated cycle disappears. The only other possible bypasses are (h,k), (b,a), with no isolated cycle. Replacing those by (h,a), (b,k) interchanges the heads of two arcs. At worst two distinct closed trails using these arcs join into one. If just one trail uses the arcs, the count can fall by at most one as well. This proves the required estimate in both cases.
* **Two shared leaves.** Contract at zero cost to obtain (h,k). Every pairing gives this bypass, losing at most one closed trail since an internal cycle requires the unique cross arc.

In every case the network obtained by the specified contraction is exactly the network of the smaller tree pair, with the same c and the low ranks shifted down by one. The savings at that step pay for any decrease in ν. Induction proves the claim. Finish on c leaves and lift the path, expanding each contracted leaf in reverse order. Lifting shifts all ranks equally in the smaller path, so even permitted rank swaps stay legal. This proves a distance bound of 2(n−c)−ν+Δ(c) in each graph.

### A sharp acyclic threshold

Consider more generally any graph with the same degree and port conditions and a pair of vertices Tᵢ,Sᵢ for each of some distinct ranks. Require one cross arc per rank, with all other internal arcs of the following types.

* Sᵢ → Sⱼ with i > j.
* Tᵢ → Tⱼ with i < j.
* Sᵢ → Tⱼ without any rank restriction.

**Claim.** If this graph is acyclic with c ≥ 2 ports of each kind, it has at most B(c) = 2^(c−1)−c pairs.

Take a topological ordering. At every cut the number of forward arcs across it, including port arcs, is exactly c. This starts at c and processing a vertex consumes two arcs and emits two. If there is a pair, choose the largest rank t and cut between Tₜ and Sₜ. The noncross input of Sₜ must be an external input, and the noncross output of Tₜ must go to an external output. Those two wires and each straddling pair's cross arc all cross the cut. Thus at most c−2 pairs straddle, already impossible if c = 2.

In the prefix, turn crossing arcs into output ports. Discard the unused input to Sₜ along with its new output port. There are now c−1 ports of each kind. For each straddling pair the prefix contains an unmatched T vertex. Suppress it, joining one incoming arc to its cross output port and the other to its other outgoing arc. This preserves the allowed types. In particular a chain of T arcs stays increasing in rank, and a predecessor of type S may lead to any T. Suppression preserves acyclicity. The prefix therefore contains at most B(c−1) complete pairs by induction. Reverse all arcs and interchange S and T to obtain the same estimate for the suffix. The claim follows from

    2B(c−1) + c−2 = B(c).

Our original graph has n−c pairs. Thus n > 2^(c−1) forces ν ≥ 1, proving the first diameter bound. Even without a quantitative packing theorem this implies 2n−Δ(n) tends to infinity. The deficit is nondecreasing by the cherry bound, and increases by at least one from c to 2^(c−1)+1.

The acyclic threshold itself is attained. Begin at c = 2 with two direct input-to-output arcs. For c ≥ 3 take two copies of the construction for c−1 with disjoint rank sets and add c−2 higher ranks. Feed c−1 inputs to the first copy. Combine its c−1 outputs in a chain of T vertices of the new ranks, increasing along the chain. Each combination emits a cross arc and one continuing arc. The last continuing arc goes to an output port. At the largest S vertex use its cross arc and the reserved input port. Split down the reverse chain of new S vertices, using the corresponding cross arc at every step. This supplies c−1 branches to feed the second copy, whose outputs give the remaining c−1 output ports. The order first copy, T chain, S chain, second copy proves acyclicity. Ranks along S and T arcs have the required directions. There are 2B(c−1)+c−2 pairs.

To realize such a graph by trees, attach arbitrary binary trees on the c input and c output branches above the low ranks, assigning the highest c−1 ranks in each. The S edges descend as a forest because each S has one noncross incoming arc, and the T edges ascend as a forest for the dual reason. Each remaining arc from an S or input to a T or output gives one common leaf label. Counting source branch slots gives c+B(c) = 2^(c−1) leaves. This sharpness concerns acyclicity only.

### From feedback arcs to many savings

For general c, if deleting f internal arcs makes the graph acyclic, cut each such arc into an output port at its tail and an input port at its head. The new width is c+f. For a cut cross arc remove its pair of vertices. At its S vertex, route the two incoming arcs to the two outgoing arcs in either order, and do likewise at its T vertex. The new input at S and the new output at T allow both suppressions while preserving the allowed types. In detail, the other incoming arc at S is from a higher S or from an input, and the other outgoing arc at T goes to a higher T or to an output. Same-type chains retain their rank inequalities. Suppression cannot create a cycle. At most f pairs were removed, so the acyclic threshold gives

    n−c−f ≤ B(c+f) = 2^(c+f−1)−(c+f),     hence f ≥ log₂ n − c + 1.

If n > 2^(c+2), at least four arcs must be deleted. Apply [McCuaig’s theorem as stated in Reed et al., (1.2)](https://thomas.math.gatech.edu/PAP/younger.pdf#page=3) to the directed line graph of the internal arcs. Its vertices are the distinct arcs, and one leads to another when the head of the first equals the tail of the second. A set of three vertices hitting every directed cycle would give three arcs hitting every original cycle. Thus there are two vertex-disjoint directed cycles in the line graph. These give two arc-disjoint closed trails in the original graph and hence ν ≥ 2. This proves the second inequality. Take c = 7 and Δ_HSPR(7) = 7 for the stated HSPR consequence, or c = 6 and Δ_RSPR(6) = 5 for RSPR.

For the asymptotic bound take c = 2. Identify the four boundary ports as one vertex. The resulting directed multigraph is balanced and connected, as the source forest descends from this vertex and the target forest ascends to it. Subdivide every arc with two private new vertices to obtain a simple Eulerian digraph, including in the case of a loop. Any feedback arc set there gives a feedback arc set in the original open graph of at most the same size, by keeping the underlying internal arcs it hits. A packing of k directed cycles there gives at least k−2 arc-disjoint cycles in the open graph. At most two cycles can pass through the boundary vertex, which has only two outgoing arcs, and subdivision merely lengthens the arcs.

Apply [Theorem 1 of Galby, Sharma and van der Steenhoven, page 3](https://arxiv.org/pdf/2611.06250#page=3) to this Eulerian digraph with k = ν+3. The packing alternative is impossible. The theorem therefore gives a feedback arc set of size O((ν+3)^4). Combining the two bounds gives

    log₂ n − 1 ≤ O((ν+3)^4),     so ν = Ω((log n)^(1/4)).

The cycle savings bound now proves the asymptotic diameter estimate, since Δ(2) = 0. With the complementary constructions in [#2309](https://github.com/woud420/left-to-solve-biology/tree/d65452a23c4fcebdfc4b3d60050ed8c6d96cbd58/evidence/ranked-spr-hspr-diameter/woud420-3) and [#2339](https://github.com/woud420/left-to-solve-biology/tree/2f309e9980765d8baa3e1caff56275a2a096dfcb/evidence/ranked-spr-hspr-diameter/woud420-4), both deficits lie between Ω((log n)^(1/4)) and O(log n). The precise asymptotic order remains open here.

## Reproduction and credit

Run python3 -I run.py with NumPy. All bounds and scores use exact integers. The largest census has 56,700 trees, within the signed 32-bit distance and adjacency arrays. The labelled path exclusion uses Python tuples and integer comparisons. There are no tolerances or search cutoffs.

The finite upper calculation reuses [#2145](https://github.com/woud420/left-to-solve-biology/tree/7d532cdb35a1086664c0ae1701d5d0b6830b0b8d/evidence/ranked-spr-hspr-diameter/woud420-1). The ascent score and ordered HSPR search build on [#2309](https://github.com/woud420/left-to-solve-biology/tree/d65452a23c4fcebdfc4b3d60050ed8c6d96cbd58/evidence/ranked-spr-hspr-diameter/woud420-3) and [#2358](https://github.com/woud420/left-to-solve-biology/tree/bb4bcca5fe25285dcc56ab9827eaf036ff83e9aa/evidence/ranked-spr-hspr-diameter/woud420-5). Earlier work includes the cherry bound in [PR 57](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/57), finite RSPR results in [PR 125](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/125), and the prior 11-leaf RSPR result in [PR 232](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/232). No earlier program, table or result file is needed for the computation.
