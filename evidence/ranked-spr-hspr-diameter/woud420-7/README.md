# A 1,024-leaf pair at distance 2,030 and sharp limits for the ascent score

The interval **[2030,2030]** is the exact distance of one labelled pair in both HSPR and RSPR. The proposed diameter formula gives 1,533. The pair has a caterpillar source, which makes the lower bound valid even with rank swaps. A full labelled HSPR path supplies the upper bound.

There are also four general results. Write G for the source ascent score minus the target ascent score, as defined below. The maxima in this note range over the two ranked trees on n leaves and a single auxiliary order.

1. For unrestricted pairs, the largest G is exactly **2n−2−D(n)**, where D(n) is least d ≥ 2 such that F_{d+1} ≥ n and F₁ = F₂ = 1. This proves optimality of the Fibonacci construction of [#2309](https://github.com/woud420/left-to-solve-biology/tree/d65452a23c4fcebdfc4b3d60050ed8c6d96cbd58/evidence/ranked-spr-hspr-diameter/woud420-3). The submitted pair reaches this maximum.
2. For a caterpillar source, let M(n) be the largest G. If m,w are positive integers with n ≤ Σ_{j=0}^w binom(m,j), then **M(n) ≥ 2n−2−m−w**.
3. With φ = (1+√5)/2 and L = log base φ of n, the asymptotic formula is

       M(n) = 2n − L − ½ log_φ L + O(1).

4. For n = F_t+1 at t ≥ 5 and also n = F_t+2 at t ≥ 6, we construct an HSPR pair at exact distance **2n−1−t**, strictly larger than the maximum gap obtainable from a single order.

Result 3 gives the RSPR diameter lower bound Δ_RSPR(n) ≥ 2n − L − ½ log_φ L − O(1), improving the leading logarithmic loss of the three-component construction in [#2339](https://github.com/woud420/left-to-solve-biology/tree/2f309e9980765d8baa3e1caff56275a2a096dfcb/evidence/ranked-spr-hspr-diameter/woud420-4). The optimality statements concern the score method. The actual diameters may exceed the score maxima.

## Moves and scores

Use reverse index i = n−rank to identify an internal vertex, so the root is 1 and the lowest internal vertex is n−1. Leaf j has identifier 1−j. For parent maps p and q and any strict linear order z on these identifiers use

    G = Σ_x ([z(x)<z(p(x))] − [z(x)<z(q(x))]),

summing over all nonroot vertices. Normally the auxiliary order differs from both the rank and the label order.

An HSPR move at v takes a current child x and an outside vertex y below v whose parent k lies above v. Cut the sibling of x, promote x to h = p(v), then attach the cut subtree as sibling of y by reinserting v. The new parents of x,v,y are h,k,v, respectively. This is [Collienne, Whidden and Gavryushkin, Theorem 2](https://pmc.ncbi.nlm.nih.gov/articles/PMC10830682/). The root permits no change. Write

    B(x,v,h) = [z(x)<z(v)] + [z(v)<z(h)] − [z(x)<z(h)].

Transitivity gives B in {0,1}, and the score drop is B(x,v,h)−B(y,v,k). Thus G is a lower bound on HSPR distance.

In RSPR one may also exchange consecutive ranks of nonadjacent internal vertices. By [Theorem 10 of the same paper](https://pmc.ncbi.nlm.nih.gov/articles/PMC10830682/), some shortest path performs all rank swaps first. The hypotheses here are rooted binary trees on the same labelled leaves at rank zero, distinct internal ranks 1 through n−1 increasing towards the root and the two stated move types. In a caterpillar every two consecutive internal ranks are adjacent. No initial swap is possible. Thus its RSPR distance to any target equals its HSPR distance, and G bounds both distances.

## Why no ascent gap exceeds the Fibonacci bound

Let t = 2n−2−G. Place all identifiers around a circle in order z. For each x except the root draw both arcs

    q(x) → x → p(x),

each going clockwise less than one turn, even if the two arcs together exceed one turn. Count arcs with multiplicity. At every vertex the number arriving equals the number departing. Consequently the number of arcs covering a point between consecutive vertices is constant. At the cut just before the first identifier, the arcs crossing are the backward arcs of the order. There are exactly t of them, one for each target ascent and each source nonascent. In particular t ≥ 2 by the two departures at the root.

### Removing arcs in reverse rank order

Process internal vertices starting at the root, in increasing reverse index. Leave all leaves unprocessed. For each processed nonroot vertex x remove the two arcs displayed above for x. Its two parents are already processed. All unprocessed vertices stay balanced since every child of such a vertex is unprocessed. The number of residual arcs covering a point is therefore constant between consecutive processed vertices when measured away from vertex positions. Denote this gap load by c. For a processed vertex v let u(v) count residual arcs passing through v with neither endpoint there. The gap immediately after v has load u(v) plus the number of arcs starting there, and the gap before has load u(v) plus the number ending there.

Define f(0) = 0 and f(i)−f(i−1) = Fᵢ−1 for i ≥ 1. The increments are nonnegative and nondecreasing. Use the potential

    Φ = Σ_{gaps} f(c) − Σ_{processed v} f(u(v)).

It is nonnegative by comparing each v with the gap immediately after it. With just the root processed, the only gap has load t and the through count is t−2. Thus

    Φ = f(t)−f(t−2) = F_{t+1}−2.

Consider processing the next internal vertex x in a gap of load c. Immediately before removal it has three incoming and three outgoing arcs, since all of its children are unprocessed. Thus c ≥ 3. The arriving arc from q(x) traverses the part of the gap before x. The departing arc to p(x) traverses the remaining part. Neither arc traverses this gap again. The gap splits into two gaps of load c−1 and the new through count at x is c−3. The resulting local potential change is

    2f(c−1) − f(c) − f(c−3) = −1

by the Fibonacci recurrence.

The other changes in Φ cannot increase it. For the arc q(x) → x, each full gap traversed is followed by exactly one intermediate processed vertex. Pair its gap decrement with the through-count decrement at that vertex. For x → p(x), each full gap traversed is preceded by one intermediate processed vertex. Pair it with that vertex instead. A gap of load a paired with a through count b has a ≥ b, so decreasing both by one contributes

    −(f(a)−f(a−1)) + (f(b)−f(b−1)) ≤ 0.

Do the first arc before the second. Even where their routes overlap, after the first deletion a full gap still carries all the surviving through arcs of either adjacent processed vertex. Thus the comparison still holds for the second deletion. Starting and ending an arc at a vertex do not contribute to its through count.

There are n−2 such insertions. Hence n−2 ≤ F_{t+1}−2 and t ≥ D(n).

### Attaining the bound

For completeness the construction from #2309 is short. Start with the root on the circle. A vertex with any child slot remaining in each tree is open. In each round use the cyclic list of open vertices at the start of the round. Immediately after each open vertex A insert a new vertex between it and the next open vertex B. Give the new vertex source parent B and target parent A. A single open vertex gives A = B. Each open vertex thereby gets one child in each tree and closes after two such rounds. Assign internal vertices by descending rank, then leaves by label, switching even in mid-round. Stop when the slots are full.

The round sizes while creating only internal vertices are 1,2,3,5,…, since a new internal vertex remains open for two rounds. Including the root, after j full internal rounds there are F_{j+3}−1 vertices. For n > 2 the last round containing an internal vertex is numbered D(n)−2 and exactly two leaf rounds follow it. For n = 2 there are just two leaf rounds. The order starts at the root. Each round has one wraparound gap contributing zero to G. Each other new vertex follows its target parent and precedes its source parent and contributes one. Later insertions preserve these comparisons. Thus G = 2n−2−D(n).

## A one-step improvement at every Fibonacci successor

For t ≥ 5 put m = F_t and n = m+1. There are HSPR pairs on n leaves at exact distance 2n−1−t. This exceeds the maximum single ascent gap 2n−2−t proved in this note.

Use the Fibonacci construction of #2309 on m leaves. Stop after assigning the m−1 internal vertices. The last internal round is full since m = F_t. The open vertices each have one or two slots in both trees. A one-slot vertex exists, coming from the penultimate internal round. No two one-slot vertices are consecutive around the circle of open vertices, since the last internal round inserted a fresh two-slot vertex into every gap. There are at least two fresh vertices.

One may recover the remaining leaves as follows. List the open vertices in cyclic order, repeating each according to its slot count. Join each source occurrence to the target occurrence two positions earlier. Indeed each pair of consecutive two-slot vertices A and B, ignoring intervening one-slot vertices, contributes two records (B,A) if no one-slot vertex intervenes. If a vertex x intervenes the corresponding records are (x,A), (B,A), (B,x). These are exactly the leaves of the final two rounds.

Choose a one-slot vertex h. Add the lowest internal vertex r with parent h in both trees, preserving ranks relatively and placing r immediately after h in the auxiliary order. At the slot level replace h by two consecutive r occurrences. Use the same cyclic shift of two to create all n labelled leaves. Insert each leaf just before its source parent, except that leaves whose source parent is r go just before h. Since h has no leaf slots left in either tree, this exception has the same score effect. No identifier lies strictly between h and r.

All nonwrapping slot pairs have the target parent strictly before the source parent, since no vertex occurs more than twice. The two wrapping pairs contribute zero to the score gap and all others contribute one. Thus the leaf contribution increases by one over the m-leaf construction. The new internal edge contributes zero. The gap is 2m−2−(t−1)+1 = 2n−2−t.

Rotate the auxiliary order to put r first and h last. Rotation preserves the score gap because both directed endpoint edge counts are balanced when taken together as in this note. Along an HSPR path this same rotation preserves every remaining gap. While r still has parent h, no strict score descent can move at r because B(x,r,h)=0. A move promoting r has B(r,h,k)=0, and a move grafting r as new child has B(r,v,h)=1. Thus a sequence of strict descents cannot alter that edge or change the children of r. Since r is the lowest internal rank, no other rank can alter one of its children by promoting or grafting a vertex from below r. In detail, a different move could promote a child of r only at r, or graft that child only at a strictly lower internal rank, which does not exist. The two cherries at r are disjoint by the shift of two. At least one move fails to decrease the score, proving distance at least 2n−1−t.

For the matching path, write a,b,r,r,c,d for the slots around the new pair. The special records are (r,a),(r,b),(c,r),(d,r). Promote the two source children and graft the two target children in the indicated orders. After contraction the replacement records are (h,a),(c,b),(d,h). These are exactly the shift-two records of a,b,h,c,d, with all other records unchanged. Thus the old pair is recovered up to relabelling, so the matching path below gives an upper bound of 2+2m−2−(t−1) = 2n−1−t.

Two lowest cherries can be aligned in at most two moves, after which the common cherry can be contracted and any smaller path lifted. Thus Δ_H(k+1) ≤ Δ_H(k)+2. Iterating backwards, this also gives Δ_H(n) ≥ 2n−1−t for all n ≤ F_t+1, though only the last point in each such range improves the unrestricted single-score maximum.

### Why the Fibonacci construction has a matching path

Here is the induction behind the path used in #2309 and in the protected-edge check. In the construction on M > 2 leaves let v be the last internal vertex, inserted in gap L,R. In the construction on M−1 leaves, the same position would be a leaf with record (R,L). Up to that insertion the constructions agree. In later rounds the only change to the open lists is deletion of v. At least one of L,R remains open for the next round. At the first insertion the root still has a slot, and thereafter between every two previously open vertices a fresh internal vertex was inserted in the previous round. Each fresh vertex retains a slot.

In the penultimate round let L′,R′ be the neighbors of v, so L′ = L or R′ = R. Adjacent leaves a,d have records (v,L′), (R′,v). In the last round, if v has neighbors L″,R″, the analogous leaves c,b have records (v,L″), (R″,v). Promote a and graft b, then promote c and graft d. The resulting cherry matches. Contracting it produces (R,L′), (R″,L″), (R′,L). If v is alone in the last round, the last leaf is shared. Promote a and graft d, then contract to obtain just (R,L′), (R′,L).

In either case the two outer records have the same multiset as (R,L), (R′,L′), so these replacements recover exactly the smaller construction up to simultaneous relabelling. In the two-move case the number of rounds stays the same. In the one-move case the empty final round disappears. The score gap therefore changes by exactly the move cost. Lift the smaller path by expanding the contracted leaf, which proves equality by induction from M = 2.

The program checks the protected pairs for t = 5 through 16. After the initial moves (two for one replacement, four for two), it implements this induction on the full labelled trees. At each v, it groups the remaining active vertices by records. The internal round that contains v may be partial in the smaller construction, so its missing internal positions first consume the corresponding leaf records. The last two rounds give the child choices above. The program verifies every move and equality of the final parent map to the target.

### Two protected vertices

For t ≥ 6 there is also an exact pair on n = F_t+2 leaves at distance **2n−1−t**. The unrestricted single-order score maximum there is 2n−2−t. This extends the one-vertex improvement to the next leaf count.

The penultimate internal round now has at least two fresh vertices, which become one-slot vertices at the end of the internal rounds. Choose two distinct such parents. Perform the same replacement at each, adding a new vertex with the chosen parent in both trees. These new vertices v and r have actual ranks one and two respectively. Assign their positions immediately after their respective parents, and place leaves before the parents as in the single replacement. In the cyclic slot list each replacement changes one slot to two consecutive equal slots. Pair slots by the same shift of two. Each new vertex has disjoint source and target cherries. The two replacements increase the Fibonacci gap by two in total, so the resulting gap is

    G = 2n−3−t.

The upper bound is G+2. First align and contract v as before. The slot list reverts to the one-replacement list, including all records near the second replacement. Then align and contract r the same way. Thus four moves lift a path of length 2F_t−2−(t−1) from the Fibonacci pair.

For the lower bound suppose there is a path of length at most G+1. By [Theorem 8 of Collienne, Whidden and Gavryushkin](https://pmc.ncbi.nlm.nih.gov/articles/PMC10830682/) choose a shortest HSPR path with nondecreasing move ranks. Its hypotheses hold for this pair of rooted binary ranked trees on the same labelled leaves, with the fixed-rank moves described above. The first move must be at v, since its children differ and higher moves cannot alter them. As in the one-vertex argument the first move cannot decrease the score. Every other move must therefore decrease it by exactly one, and the first move must have score drop zero.

Rotate the order so v is first. During the initial block of moves at v write xᵢ for the child promoted in move i, yᵢ for the newly grafted child, hᵢ for the old parent of v and kᵢ for the old parent of yᵢ. All inequalities in this paragraph use the rotated auxiliary order. With v first the drop is

    [xᵢ > hᵢ] − [yᵢ > kᵢ].

Since h₁ is last, the first term vanishes on the first move. Thus yᵢ < kᵢ for every move of this block, and xᵢ > hᵢ for all but the first. At step i+1 the latest child yᵢ precedes hᵢ₊₁ = kᵢ and cannot be promoted. Hence each promotion takes the other child. In particular xᵢ₊₂ = yᵢ whenever step i+2 exists. If there are b moves in the block, for 1 ≤ i ≤ b−2 this forces

    kᵢ > yᵢ = xᵢ₊₂ > hᵢ₊₂ = kᵢ₊₁.

It follows that k₁ through k_{b−1} are distinct. Here b ≥ 2 since the cherries at v are disjoint.

The parent of r is unchanged throughout this block. A move at v can remove an original child of r only by grafting it, which requires kᵢ = r. To remove both original children would therefore require k_b = r. But in that case v itself is a child of r at the end of the block. Thus in every case the children of r still differ from their target, which consists of two leaves disjoint from the original cherry.

A move at r is necessary next, since all higher moves preserve its children. Rotate the order to put r first. Its parent is still last, so the move cannot decrease the score. This contradicts the required strict decrease after the first move. The exact distance is G+2 as claimed.

The additional two-vertex check covers t = 6 through 16. The program verifies both protected positions in the cyclic order, both disjoint cherries, the ascent gap and every move on the two labelled trees. The exclusion of shorter paths uses the argument above.

## A binomial construction from a caterpillar

Write N = n−1 and let m,w be as in result 2. To choose the internal vertices of the target, form an ordered binary tree of words in left and right of lengths at most m−1 with at most w−1 left turns. The root is the empty word. This tree has the following vertex count.

    Σ_{j=0}^{m−1} Σ_{i=0}^{w−1} binom(j,i)
      = Σ_{i=1}^w binom(m,i) ≥ N.

This follows from the hockey-stick identity. Keep just the first N vertices in preorder, visiting a vertex before its left subtree and that before its right subtree. This set contains all its ancestors.

Use preorder as the auxiliary order on internal vertices. Assign reverse indices by increasing depth, taking the reverse of preorder within each depth. Every target parent has a smaller reverse index. For the source take the internal chain with p(i) = i−1. All its within-depth transitions score one, with at most m−1 exceptions at transitions between depths. No target internal edge scores one. The internal score gap is at least N−m.

### Placing the labels

For an internal vertex v, let H consist of the vertices at or after v in preorder. The forest induced by H has at most w roots. One is v, and any others begin the pending right subtrees where the path to v turned left. Truncation can only remove pending subtrees. If H has h vertices and r roots, its h−r internal edges use h−r of the 2h child slots there. All its internal children lie in H. So the target has h+r free slots in H. The source has at least h−1 free slots strictly after v, one for each such vertex on the chain.

List the n free source slots P[1],…,P[n] in decreasing auxiliary order of their parents, recording repeated parents with multiplicity. Likewise list target slots Q[1],…,Q[n]. Put d = min(n,w+1). Assign leaf i to P[i] and Q[i+d], using cyclic indices.

For i ≤ n−d, Q[i+d] must precede P[i]. Otherwise at v = P[i] there are at least i+d target slots at or after v and at most i−1 source slots strictly after v. This difference would exceed w+1, contradicting the preceding count. Insert each leaf immediately before its source parent in the auxiliary order, breaking ties by label. Every source leaf edge scores one. The first n−d target leaf edges score zero. Hence

    G ≥ (N−m)+(n−d) ≥ 2n−2−m−w.

## Sharp asymptotics for scores from a caterpillar

Here we show why the logarithm of a logarithm in result 3 has coefficient ½.

### A converse via ordered forests

Consider any caterpillar source, target and order. Partition the internal sequence 1,…,N into m maximal runs decreasing in the auxiliary order. There are m−1 nonascending source edges internal to the chain, meaning those whose child fails to precede its parent. Let b count target internal edges that score one and let d be n minus the leaf contribution to G. Thus

    t = 2n−2−G = m−1+b+d.

Delete the b scoring target internal edges, leaving a forest. In each remaining edge the parent precedes its child in the auxiliary order and has a smaller reverse index. They cannot lie in the same decreasing run. Each component therefore has height at most m, counting vertices on a root-to-leaf path. The auxiliary order on internal vertices is a topological order of this forest, parents first.

For a nonempty suffix H of this order starting at v, let h be its cardinality and r the number of roots it induces in the forest. The h−r surviving edges within H are all the surviving internal edges whose parent lies there. At most b deleted edges also used child slots in H. Hence at least h+r−b target leaf slots are at or after v. At most h source leaf slots are strictly after v, since only the last chain vertex has an extra slot. At least r−b of the former slots must be paired with a source parent at or before v. Those leaves contribute at most zero apiece to G. Every leaf contributes at most one, so d ≥ r−b. Thus every suffix has at most W = b+d roots, including the initial suffix consisting of the whole forest.

For height ≤ m and at most j roots in every suffix, a single binary tree has at most

    B(m,j) = Σ_{i=1}^j binom(m,i)

vertices. Indeed use induction with B(0,j) = B(m,0) = 0. When there are two subtrees, the one completed first has at most j−1 roots in each nonempty suffix of its restricted order. At the corresponding cut at least one vertex of the other subtree remains and supplies another root. The other subtree has bound j. This also allows zero or one subtree. Pascal's identity gives 1+B(m−1,j−1)+B(m−1,j) = B(m,j) for positive m,j. The argument permits arbitrary interleaving of the subtrees.

For a forest, order its components by completion. If a component has ℓ components after it in this list, those supply at least ℓ additional roots throughout its nonempty suffixes. Summing the tree bounds therefore gives

    N ≤ Σ_{j=1}^W B(m,j),         m+W = t+1.

### Estimating both directions

Let ρ = φ^(−2), so 1−ρ = φ^(−1). The numbers

    p_i = binom(m,i) φ^(−m−i)

are the binomial probabilities with m trials and success probability ρ. Their maximum is of order 1/√m and so are the terms with i = ρm + O(1). To see this directly, the ratio of successive terms is (m−i)ρ / ((i+1)(1−ρ)), placing a mode at floor((m+1)ρ). Within √m of this mode all the ratios are 1+O(1/√m). Products of up to √m such ratios and their inverses stay between fixed positive constants for large m. This gives the upper bound by summing those terms. For the lower bound, variance mρ(1−ρ) ≤ m/4 and Chebyshev's inequality put at least three quarters of the mass within √m of the mean.

It follows by two geometric sums that Σ_{j=1}^W B(m,j) = O(φ^(m+W)/√m). If m ≥ (t+1)/3 this is O(φ^t/√t). For smaller m use the elementary bound W·2^m ≤ (t+1)·2^((t+1)/3), also O(φ^t/√t). Hence n = O(φ^t/√t). Taking logarithms first gives t ≥ L−O(1), then t ≥ L+½ log_φ L−O(1).

Conversely, for any large integer t choose m nearest to t/(1+ρ) and w = t−m. Then w = ρm + O(1), and binom(m,w) is at least a positive constant times φ^t/√t. Thus taking t = ceil(L+½ log_φ L+C) for a sufficiently large constant C gives capacity at least n in the construction above. This proves result 3 in both directions.

## Finite certificate

Run python3 -I run.py with the standard library. The witness line gives the source and target parent maps, the auxiliary order and all 2,030 move triples (v,x,y) in the identifiers above. All computations use exact integers.

Here m = 11 and w = 5 give capacity 1,024 by binomial symmetry. The source and target scores are 2,036 and 6. The program checks every child count, rank inequality and label, and the entire source chain. Also F₁₆ = 987 and F₁₇ = 1597, so D(1024) = 16 and this pair reaches the unrestricted maximum score gap.

The routine choose_path tries orderings of the unshared children to align each lowest remaining cherry. The score test and deterministic tie choices there only find a path. The certificate is the subsequent replay on the uncontracted, fully labelled tree. It checks the legal promotion and graft at each rank, all 2,030 unit score drops and exact equality of the final parent map to the target. The ascent proof excludes every shorter path. The exhaustive BFS in the brief would require visiting 1,024! · 1,023! / 2^1,023 trees. The matching lower and upper certificates here establish the pair distance directly. The exact diameter at 1,024 is left open.

This builds on the Fibonacci example in #2309, the RSPR lower bound in #2339 and the triangular caterpillar family in [#2442](https://github.com/woud420/left-to-solve-biology/tree/dbeaa5c434a97529291971f9ee00d872343cae5b/evidence/ranked-spr-hspr-diameter/woud420-6). The earlier [PR 57](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/57) uses the same two-move cherry bound. [PR 232](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/232) and [PR 242](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/242) also certify distances at smaller orders. The proof and replay here are self-contained apart from the stated ranked-tree move and rank-swap theorems.
