# Matching leading terms for both ranked SPR diameters

Let Δ be either the HSPR diameter or the RSPR diameter and put φ = (1+√5)/2. I obtain

    2n − log_φ n − O(log log n) ≤ Δ(n) ≤ 2n − log_φ n + O((log log n)²).

In particular **(2n − Δ(n))/log_φ n tends to 1** for both graphs. This determines the leading constant in the logarithmic deficit. The lower bound comes from the binomial construction. The new result is the upper bound, which improves the logarithm from base 2 in [desk candidate #2509](https://github.com/woud420/left-to-solve-biology/tree/f90fa7a3534ab169e212dbdaee1407ebbc9a31a4/evidence/ranked-spr-hspr-diameter/woud420-8) to base φ. The exact diameters for arbitrary n remain undetermined.

The computational interval **[524258,524258]** is the exact distance in both graphs of one labelled pair on 262,144 leaves. The proposed diameter formula gives 393,213. The checker constructs the trees and replays all 524,258 moves. This supplies a finite diameter lower bound.

## Proof outline

Section 1 gives the computational certificate and the asymptotic lower bound. Section 2 recalls how a directed graph for an arbitrary pair yields a move saving per packed cycle. If its closed version packs at most k cycles, optional transpositions partition it into at most 2^O((log k)²) acyclic pieces of width at most k, plus as many exceptional vertices.

Sections 3 and 4 are the main new steps. For an acyclic piece, we keep track of which source and target branches contain the same leaves as high ranks are processed. This lets us identify particular cross arcs which we can traverse backwards in a cycle, by paying extra moves at lower ranks and recovering the cost at the reversed rank itself. We show two facts.

1. If no such cycle exists, the piece has at most O(k² φ^k) vertices. This uses a Fibonacci potential and a separate count of steps at which it stays constant.
2. If many disjoint pieces contain such cycles we can save at least one move per piece simultaneously. This uses the actual HSPR alignments at the lower ranks.

Section 5 partitions oversized pieces further and combines two bounds on the same distance. Only the packing argument needs the external polynomial bound for Eulerian directed graphs.

## 1. Moves and the exact certificate

Use identifier 1−j for leaf label j and reverse index n−i for internal rank i. Write p and q for the source and target parent maps. Each is checked to have precisely the required domain, two children at every internal vertex and parents strictly above their children. The root is 1.

An HSPR move at v promotes a child x to h = p(v) and grafts the other child next to y, where y is below v and k = p(y) is above v. This gives the new parents h,k,v for x,v,y respectively. The graft edge spans v, so it lies outside the subtree at v. These are the nontrivial fixed-rank moves of [Collienne, Whidden and Gavryushkin, Theorem 2](https://pmc.ncbi.nlm.nih.gov/articles/PMC10830682/). The root has no such move.

For an arbitrary auxiliary linear order z of all identifiers let C(a,b) be the indicator that a precedes b. Score a tree by summing C(child,parent) over its edges. By transitivity,

    B(x,v,h) = C(x,v) + C(v,h) − C(x,h)

is zero or one. A move drops the score by B(x,v,h) − B(y,v,k), at most one. Thus the score gap is an HSPR distance lower bound. In RSPR one may also swap consecutive nonadjacent internal ranks. [Theorem 10 of the same paper](https://pmc.ncbi.nlm.nih.gov/articles/PMC10830682/) applies here to rooted binary trees on the same labelled leaf set, leaves all at rank zero, internal ranks distinct and increasing towards the root, with exactly the two indicated move types. A shortest RSPR path exists with all rank swaps first. For our caterpillar source every consecutive pair is adjacent, so no first swap is possible. The two distances coincide.

For the construction below take m = 19 and w = 9. It produces

    n = Σ_{j=0}^9 binom(19,j) = 262,144
    source score = 524,268
    target score = 10.

The gap is 524,258. The routine choose_path processes ranks from the lowest upward, trying both orders of the two children whenever necessary. It indexes active vertices by their two parents. A fixed integer recurrence for breaking ties, initialized to 0 and restarted at reverse index 90 with 825, specifies one path reproducibly. Only the resulting triples matter. Starting afresh from p, replay checks every triple on the fully labelled tree, including its spanning-edge conditions, the score drop of one and final equality to q. This verifies the matching upper bound without any assumption of completeness of the path finder.

### Lower estimate for all n

Here is the binomial construction from [desk candidate #2462](https://github.com/woud420/left-to-solve-biology/tree/7a984d7a7be3a738af5122b16dc611af71f4fe78/evidence/ranked-spr-hspr-diameter/woud420-7). Choose positive integers m,w with n ≤ Σ_{j=0}^w binom(m,j). As target internal vertices use binary words of length less than m with fewer than w left turns, taking the first n−1 in preorder. There are enough by summing binom(length,number of left turns), using the hockey-stick identity. The parent deletes the last letter. Preorder truncation keeps all ancestors. Assign increasing reverse indices by increasing depth, within each depth in reverse preorder. For the source take the chain with parent i−1 at reverse index i > 1.

Use preorder for z on internal vertices. The source scores one at each within-depth step of the chain, for at least n−1−m. The target scores zero internally. To assign the leaves, list all free child slots in decreasing preorder, with repeated parents, separately in source P and target Q. Both lists have n entries. For d = min(n,w+1) assign leaf j to P[j] and Q[j+d] with cyclic indices.

For any internal vertex v the suffix beginning there in preorder induces a forest of at most w roots. They consist of v and at most one pending right subtree per left turn on the way to v. With H vertices and r roots in this suffix, H−r internal edges use its child slots, so it has H+r free target slots. The source has at least H−1 free slots strictly after v. For j ≤ n−d, Q[j+d] therefore precedes P[j]. Otherwise at v = P[j] there would be at least j+d target slots at or after v but at most j−1 source slots strictly after it, a difference exceeding w+1. Put each leaf immediately before its source parent, breaking ties by label. All source leaf edges score one and at least n−d target leaf edges score zero. The gap is at least 2n−2−m−w.

To choose m,w, count binary words with letters of weights 1 and 2 and total weight b. Their number is F_{b+1}, by the Fibonacci recurrence with F₁ = F₂ = 1. For each possible number w of weight-two letters the count is binom(b−w,w). Excluding the single word with w = 0, some w ≥ 1 gives at least (F_{b+1}−1)/b words. For sufficiently large n one can take b = ⌈log_φ n + 2 log_φ log_φ n⌉, since F_{b+1} ≥ φ^{b−1} by induction. This gives at least n words. Put m = b−w to obtain the stated lower estimate. Candidate #2462 gives a sharper second-order term.

## 2. Turning packed cycles into HSPR moves

The move bound in this section comes from [desk candidate #2442](https://github.com/woud420/left-to-solve-biology/tree/dbeaa5c434a97529291971f9ee00d872343cae5b/evidence/ranked-spr-hspr-diameter/woud420-6).

In this part use actual ranks i. Form an open directed graph with two inputs and two outputs. Each nonroot internal rank has two vertices Sᵢ,Tᵢ and a cross arc Tᵢ → Sᵢ. Direct source edges down the tree and target edges up. Join the two copies of each leaf and suppress it to form a single arc from source parent to target parent. Replace the two root incidences in the source by separate input ports and those in the target by separate output ports. An input can go directly to an output. Arcs are distinguished even when parallel. Every internal vertex has indegree and outdegree two.

Let ν be the maximum number of arc-disjoint directed cycles. I claim

    distance ≤ 2(n−2)−ν.

At each vertex pair the incoming arcs bijectively to outgoing arcs. This partitions all arcs into input-to-output trails and closed trails. The maximum possible number of closed trails is ν. Each closed trail contains a directed cycle, and conversely a packing prescribes compatible pairings that can be completed arbitrarily.

Align the two lowest cherries and contract the resulting common cherry. The smaller path lifts by expanding its contracted leaf and increasing all its ranks by one. Write r for the lowest rank, h,k for the two parents of that rank, and (a,b) for a leaf whose source parent is a and target parent is b. Use ports in place of root incidences as needed. Start with maximizing pairings and consider bypassing Sᵣ,Tᵣ along them.

* For disjoint cherries, label the four relevant records (r,a),(r,d),(b,r),(e,r) so the chosen pairings give (h,a),(b,d),(e,k). Indeed one incoming arc from h chooses one of the first two records, and one of the last two feeds the cross arc. Promote the two source children in the indicated order, grafting the two target children in their indicated order. Contracting gives precisely those bypasses. No closed trail is wholly removed. Two moves suffice and the smaller packing number is at least ν.
* With one shared child, the records are (r,r),(r,a),(b,r). Promote the unshared child and graft the missing child. The bypasses are (h,a),(b,k). These are the pairings that isolate the shared leaf and cross arc as a cycle, or that route through those arcs with the same bypasses. The only other possible bypasses are (h,k),(b,a) with no isolated cycle. In that case exchange their two heads to obtain the desired bypasses. If two different closed trails used them, they join into one. If at most one closed trail used them, at most one can disappear. In every case the new packing number is at least ν−1 for the cost of one move.
* With identical cherries every pairing leaves the bypass (h,k). At most one closed trail lies wholly in the removed pair because there is only one cross arc. No move is needed.

In all cases the remaining graph is the smaller open graph. Induction down to two leaves proves the claim.

### From cycles to a schedule of optional transpositions

Identify all four ports of the original graph to one boundary vertex, giving a balanced directed multigraph D. Let k be the largest number of arc-disjoint directed cycles in D. At most two cycles in a packing pass through the boundary vertex, so ν ≥ k−2. Also, a maximum packing decomposes all arcs into k simple directed cycles. Otherwise the nonempty balanced remainder contains another cycle. In particular k ≥ 2, as each vertex has two outgoing arcs.

The external graph result used here is [Galby, Sharma and van der Steenhoven, Theorem 1, p. 3](https://arxiv.org/pdf/2611.06250#page=3), which gives a polynomial bound for a feedback arc set of an Eulerian digraph in terms of its arc-disjoint cycle packing number. Subdivide each arc twice with private vertices to remove loops and parallel arcs. The result is balanced and connected, by the two trees and the boundary vertex. Subdivision preserves the packing number, since every cycle using a subdivision vertex follows the whole subdivided path. Apply the theorem with parameter k+1, ruling out its packing alternative. Keep the original arcs hit by its feedback set. This gives a feedback arc set F of D of size h = O((k+1)^4). An original cycle missing F would survive subdivision without hitting that set.

Cut each arc of F into an output from its tail and an input to its head, labelled alike with that arc. The remaining graph is acyclic. The maximum decomposition prescribes incoming-to-outgoing pairings through the vertices. Cutting the cycles at F now gives h directed paths, called strands, from inputs to outputs. Every vertex is on two distinct strands, since a single strand cannot revisit a vertex in an acyclic graph. Label each strand by its input. Its output label defines a permutation π on F. Its k permutation cycles are exactly the original cycles cut at their marked arcs.

Read the vertices in a topological order. Each vertex presents an optional transposition on its two incident strands. To see the effect, send one token down each strand. At any chosen vertex exchange the two tokens as they pass, using the other bijection there. Each strand sees its vertices in the order of this schedule. If the exchanged tokens produce a permutation τ of input labels to final strands, reconnecting F gives the permutation π∘τ. Each of its cycles yields an arc-disjoint closed trail of D, since each local bijection uses both outgoing arcs exactly once.

**Restriction.** No subsequence of the schedule can realize just one transposition of two strands in the same cycle of π, fixing all other strands. Such a transposition splits that permutation cycle into two and leaves every other cycle intact. This would give k+1 arc-disjoint closed trails, contradicting maximality.

### A nested partition

For a contiguous interval I of the schedule, call a transposition available in I if some subsequence of I has exactly that permutation, with all other strands fixed. For each available transposition mark two positions in I.

* Mark the earliest possible last position of a realizing subsequence.
* Mark the latest possible first position of a realizing subsequence.

There are at most h(h−1) marks. Delete these positions to form child intervals, the consecutive unmarked runs. For every child J, every transposition available in J is available **both strictly before and strictly after J within I**. Indeed the first marked position for that transposition is no later than the end of J and lies outside J, hence before J. The second is no earlier than the start and must be after J. The two exterior realizations need only have the same permutation.

Initially set aside the single boundary vertex, leaving at most two intervals. Apply the marking partition recursively for L = ⌈log₂ k⌉ levels. In a final interval J make an undirected graph on the h strands with one edge for each interacting pair in J, ignoring multiplicities.

**Doubling claim.** For any path of positive length at most 2^j in this graph with distinct vertices, the transposition of its endpoints is available in the j-th ancestor of J, for 0 ≤ j ≤ L.

For j = 0 the edge itself realizes the transposition. At the next level, a short path already covered still works. Otherwise split the path into two nonempty paths of at most half the new length bound. With endpoints a,c and midpoint b, both (a b) and (b c) are available in the child interval by induction. Realize (a b) strictly before the child, then (b c) inside it, then (a b) strictly after it. This is exactly (a c) in the parent, proving the claim.

If a component contains more than k strands, take a connected subtree on exactly k+1 of them. Two lie in the same cycle of π. Their path has at most k edges. By the doubling claim their transposition is available, contradicting the restriction. Thus every component uses at most k strands.

### Counting the vertices

In one final interval, take the vertices whose gates belong to one component. Keep the uncut arcs between them. All other incident arcs become ports, including each cut arc even if both endpoints are in the piece. Every participating strand contributes exactly one input and one output. Indeed its visits to the interval are consecutive along the strand by the topological order, and all its visits there must belong to this component. Thus each nonempty piece has 2 ≤ c ≤ k ports in each direction.

There is no boundary vertex left. A missing cross arc gives its own port at each remaining endpoint. Write M = 2(1+h(h−1))^L. There are at most M final intervals and M−1 set-aside vertices, including the boundary and all marked positions. For this count allow empty children at a split, so that b marked positions give b+1 children. The number of pieces is at most hM.

## 3. The local Fibonacci bound

Here and below we use pieces of the open graph. A piece has c input and c output ports (one incidence each), internal indegree and outdegree two, one Tᵢ → Sᵢ cross arc per complete pair of vertices, and otherwise only decreasing-rank S to S, increasing-rank T to T and unrestricted S to T arcs. A missing cross arc is replaced at each remaining end by a port. A port can also join directly to another port. Each nonempty acyclic piece needs c ≥ 2. At every cut of a topological ordering exactly c arcs cross it, counting inputs before all vertices and outputs after all vertices. Processing a vertex consumes and emits two arcs.

In an acyclic piece, suppress every vertex with a missing cross arc. For each such vertex fix any bijection from its two input arcs to its two output arcs. Replace each resulting path by one arc. The same types are preserved. An unmatched S has a port in place of its cross input, so any internal predecessor is a higher S. Dually an unmatched T has a port for its cross output and any internal successor is a higher T. The graph remains acyclic. At most 2c vertices were suppressed. We work temporarily in the resulting graph G of complete pairs. All later prescribed paths in G will expand back along these arc-disjoint paths.

### 3.1. A sequence of bipartite graphs

Regard the S arcs as a forest growing downwards from the inputs and the T arcs as a forest growing downwards from the outputs when reversed. The arcs between the forests, including any with one or both endpoints at ports, are called leaves. Ignore cross arcs in forming these forests.

Process the complete pairs in decreasing rank, starting with none processed. At each stage the **source slots** are the unfilled branches at inputs or processed S vertices. Each stands for a nonempty set of leaves below it, and these sets partition the leaves. Define target slots analogously. The bipartite multigraph H has one vertex per slot on its respective side, and one edge per leaf joining the two slots containing it.

Processing rank i splits one source slot, located at V (the parent of Sᵢ), into the two child slots located at Sᵢ. It also splits one target slot located at U (the parent of Tᵢ) into the two at Tᵢ. When a parent is a port, its location is that port. These are vertex splits distributing incident edges. Components only split, never merge. The two split slots share no edge. Such an edge would give a path from Sᵢ to Tᵢ, contradicting acyclicity since Tᵢ → Sᵢ is present.

Call rank i **eligible** if all four freshly created slots lie in components containing cycles of H, immediately after both splits. Here a pair of parallel edges counts as a cycle. All components, trees and cycles in H are undirected.

To G add an arc Sᵢ → Tᵢ at every eligible rank. Call a simple directed cycle in the augmented graph **nontrivial** if it is not just one new arc and the original cross arc at the same rank.

**Local claim.** If the augmented graph has no nontrivial cycle then the number of pairs in G is at most

    B(c) = W₀ + (2W₀ + 1)(28c² + 8c),
    W₀ = Σ_{a=1}^c (F_{a+2} − 1),

where F₁ = F₂ = 1 and F follows the Fibonacci recurrence. In particular B(c) = O(c² φ^c).

Contract all eligible pairs in the augmented graph, omitting the two opposite arcs within each such pair. The resulting graph is acyclic. Otherwise a simple cycle lifts by joining the entry and exit within each contracted pair by at most one internal arc, giving a nontrivial cycle. Order the contracted graph topologically, then expand each eligible pair as consecutive Tᵢ,Sᵢ in that order. This fixes a topological order of G throughout the proof. In it, for every eligible rank,

    V < Tᵢ < Sᵢ < U.

The first and last inequalities follow from adjacency of Tᵢ,Sᵢ and the two noncross parent arcs. All input ports precede all vertices and output ports follow all vertices.

### 3.2. Locking one edge per tree component

Keep one distinguished edge, called a lock, in every tree component of H and none in the other components. A slot incident to a lock is locked and all other slots are free.

Initially choose the locks arbitrarily. A component which is a tree can never become cyclic by splitting a vertex. Splitting one of its vertices gives two trees. Retain the old lock where it goes, and choose a lock in the other tree incident to the new slot there. This is possible since both fresh slots have positive degree. Apply the rule sequentially if both splits are in the same old tree. Each such split therefore creates exactly one new lock and, if it split a locked slot, one child also inherits the old lock.

For slots split in previously cyclic components, consider the result after both splits. In each resulting tree choose a lock incident to some fresh slot. There is such a slot since splitting a vertex only creates components touching the split. In all cases every new lock joins a fresh slot to an older free slot. This follows from the absence of any shared edge between the two split slots. In particular at least one lock is created at every ineligible rank.

Read the free slots in our fixed topological order. Write + for a free source slot and − for a free target slot. Let C be the running excess of + over −. It begins and ends at zero and lies between 0 and c. To see this, delete the processed vertices but retain each slot as a wire beginning or ending at its location. Each lock defines a directed path from its supply to its demand through the corresponding leaf, using the S and T forests on unprocessed vertices. Distinct lock paths are arc-disjoint since their endpoints lie in distinct components of H. Remove those paths. The residual unprocessed vertices are balanced, so between positions C counts the remaining arcs crossing the cut. They are a subset of the c original crossing arcs. Slots at a single location have the same sign, so the same bounds hold within a tie.

Set f(a) = F_{a+2}−1 for a ≥ 0. Give the word the integer potential

    W = Σ over − signs of f(C immediately before the sign).

Equivalently sum f(C immediately after the sign) over + signs, since every upward crossing of a level has a corresponding downward crossing. Initially W ≤ W₀. We will use that f increases strictly on the nonnegative integers. Moving a + rightwards or a − leftwards without making C negative cannot increase W. Each exchange of a + followed by a − to the opposite order strictly decreases W. Removing a + and a later − also strictly decreases W, since the removed demand had positive weight and the intermediate levels only drop.

### 3.3. Change of potential in one step

Write t and s for the positions of Tᵢ and Sᵢ, so t < s. At an eligible rank both old slots were free and the four new ones stay free. Replace a + at V and a − at U by −− at t and ++ at s. For comparison first move the old + and − next to one another, in that order, at the site of the consecutive pair t,s. These shifts cannot increase W. They preserve nonnegativity because the final word has at least as large a decrease in each intermediate level. If the level immediately before this adjacent +− is a, the new word has −−++ there and a ≥ 2. The change from that comparison word is

    f(a) + f(a−1) − f(a+1) = −1.

For the remaining steps let r and q count new locks incident to the fresh target and source slots respectively. Thus r+q ≥ 1. A new target-side lock uses an old free supply at some position before t, by its directed path. A new source-side lock uses an old free demand after s. If an old split slot was locked, its side creates exactly one new lock in addition to the inherited lock, and neither of its children is free.

Here are all possibilities, in terms of the free word.

* If r,q ≥ 1, first take the case r = q = 1. Move the old demand at U to t if it was free, and the old supply at V to s if it was free. Delete the old free supply before t and old free demand after s used by the two locks. This strictly decreases W. If r = 2, additionally delete the remaining fresh demand at t and the earlier supply used by the second lock. If q = 2 do the dual deletion at s.
* If r ≥ 1 and q = 0, the split supply at V was free. For r = 1 move this supply and the supply before t used by the lock to s, giving the two fresh supplies there. Move the demand at U to t if it was free. If that demand was free, the result is a strict decrease. When U precedes s the supply before t passes the old demand at U. When U follows s the demand passes the newly placed supplies. For r = 2, as before, additionally delete the demand at t and a preceding supply.
* If q ≥ 1 and r = 0, reverse the order and interchange the signs to get the previous argument, using the equivalent expression for W.

All intermediate words in these comparisons stay nonnegative. In every case shifting supplies to the right or demands to the left, or deleting a supply and a later demand, only lowers the cut levels. The final levels are nonnegative by the path interpretation. This reasoning also covers repeated slots at a single position.

Consequently W never increases. The only way it can stay unchanged is one of two symmetric cases. In one, the old target slot is locked. Two old free supplies move to s, passing no free demands. In the other, the old source slot is locked and two old demands move to t, passing no free supplies.

### 3.4. Bounding the steps with no decrease

Mark both vertices Tᵢ,Sᵢ at each step that strictly reduces W. This marks at most 2W₀ positions. Consider an interval J of consecutive unmarked vertices between marks, also allowing the initial and final intervals.

At any stage all free supplies located in J precede all free demands there. Initially there are none. A marked step can remove old slots from J but creates none there. An unmarked step only moves two supplies rightwards without passing a demand, or two demands leftwards without passing a supply. This preserves the stated order. Hence J contains at most c free slots of each sign at any stage, by the bound on C.

Give each tree component of H a label when it first appears, either initially or by splitting a component that was cyclic. Its descendant components keep that label under all further splits. The first appearance of a tree from a cyclic component occurs at a marked step. Indeed a step of unchanged W already creates a new lock in a pre-existing tree at its locked split slot, and has no other new lock.

For each label consider its graph at first appearance. Expand each slot of that tree component to its whole unprocessed branch, including the arc leaving or entering the slot at the processed location or port. Join the two sides by the component's leaf arcs. This undirected graph is connected. Ignore all cross arcs. Graphs for different labels are arc-disjoint, since new labels can only arise from components disjoint from all already labelled leaf sets, and every forest arc in an expanded branch has a nonempty set of leaves below it.

Each label graph contains a port or a fresh slot at a marked vertex at its first appearance. Hence at most 2c label graphs can contain an unprocessed vertex in J at their first appearance. Each such graph must cross at least one of the two boundary cuts of J. Each cut has at most c arcs.

Fix one such label. In its initial tree component there are at most 2c+2 slots located in J, counting the one locked pair as well. At most 4c further slots outside J have a branch meeting J. Each such branch uses a boundary arc and each boundary arc belongs to at most one source branch and one target branch. Thus at most 6c+2 vertices of this tree component can be incident to leaf arcs with both endpoints in J. Since it is a tree, there are at most 6c+2 such leaf arcs.

Let b be the number of unprocessed S,T vertices of this label in J at its first appearance. Count their 2b child incidences. Same-side internal arcs within J account for at most b by unique parenthood. Internal leaf arcs account for at most 2(6c+2). Boundary arcs account for at most 2c. Therefore b ≤ 14c+4.

Each unchanged step splits a locked slot on at least one side. Charge it to the vertex on that side, which lay in an unprocessed branch of the corresponding label at first appearance. Different steps charge distinct vertices. Thus J is charged at most 2c(14c+4) times. Including the at most W₀ decreasing steps and the at most 2W₀+1 intervals proves the local claim.

## 4. A nontrivial augmented cycle pays for a saving

Suppose the open graph has been divided into disjoint vertex pieces, with all cut arcs treated as ports on their respective sides. Arcs may also be cut within a piece. Take any number of acyclic pieces whose reduced graph G has a nontrivial augmented cycle as above. We will show that we can save at least one move per such piece, simultaneously, compared with 2(n−2). This is a second construction of a path. It need not preserve any savings of the earlier maximum packing.

### 4.1. Choosing a cycle and a side at each reversed arc

In each such G choose a nontrivial simple cycle Z minimizing the number of new arcs Sᵢ → Tᵢ. At least one is necessary by acyclicity. Call their ranks selected. On Z such a reversed arc is entered from the source parent and left towards the target parent, since otherwise the cycle is trivial. At this rank we plan to force identical cherries at the start of the rank's processing. Contracting them for free will give exactly this parent-to-parent passage.

For each selected i at least one of the following is true, with reachability in G before augmentation.

* No vertex of Z other than Sᵢ is reachable from Sᵢ.
* No vertex of Z other than Tᵢ can reach Tᵢ.

For one selected rank both properties follow by acyclicity of G, using the rest of Z from Tᵢ to Sᵢ. Otherwise let p and j be the preceding and following selected ranks cyclically. The original directed stretches of Z go from each selected T to the next selected S.

Suppose the first property fails. Take a path from Sᵢ to Z and stop at its first other vertex on Z. Its interior avoids Z. The stretch ending at Sᵢ is impossible by acyclicity. If the meeting point is S of some selected rank or is internal to a stretch, the shortcut from Tᵢ through Sᵢ to that point and then along Z back to Tᵢ is a simple cycle. If the meeting point is a selected T other than Tᵢ, the same shortcut also skips the reverse arc entering that T. In every case it is nontrivial, since it includes Tᵢ → Sᵢ and the only possible reversal at i is omitted. Thus it cannot skip another reversed arc. The meeting point must lie on the stretch from Tᵢ to Sⱼ and we obtain a path from Sᵢ to Sⱼ with only that final stretch on Z after leaving Sᵢ. Dually, if the second property fails, Tₚ reaches Tᵢ. If both fail, concatenate Tₚ to Tᵢ, the original Tᵢ → Sᵢ and Sᵢ to Sⱼ. This is a directed path by acyclicity. Its first and last portions can be taken with interiors off Z except on the incoming and outgoing stretches at i, by the first-meeting argument. Following the rest of Z from Sⱼ to Tₚ closes a simple cycle omitting i. Even if p = j it is nontrivial, since the new path contains Tᵢ and Sᵢ. This is a contradiction.

Choose a side satisfying the property, calling it the source or target side respectively. For a chosen source side we will prescribe two paths starting from Sᵢ, one on each child branch, ending at distinct lower T vertices. Each endpoint reserves its cross arc as a possible place for one extra move. For a chosen target side use the reverse construction, prescribing paths from lower S vertices to Tᵢ. All chosen source-side branch sets are disjoint as sets of leaves. An overlap would make one Sᵢ reach another selected S. The dual fact holds for target-side choices. All these paths avoid the rest of Z. No source-side path or its reserved cross arc meets a target-side path or its reserved cross arc. Such an intersection would give a path in G from a selected source S to a selected target T on Z.

### 4.2. Finding the two paths for each chosen side

Here is the construction for source-side choices. The target construction reverses all arcs and exchanges the two forests.

Each requested branch at Sᵢ must supply a leaf whose T path can be stopped at an internal rank below i, reserving a distinct cross arc there. We first assign leaves, then choose where to stop. Consider the stages of H immediately after processing rank i, now visiting the stages in **increasing** order of i. Hence the slots only coalesce. When we visit the stage for a request still unassigned, its own slot lies in a cyclic component by eligibility. In that component assign leaves to every still unassigned request whose leaf set meets the component, including requests for higher ranks.

To do this, note that each such request contains the whole leaf set of at least one current source slot in the component. This follows by refinement of the slots, as all pending request ranks are at least i. Choose such a slot for each. They are distinct by disjointness of the request sets. Give every vertex an outgoing edge by orienting a cycle around itself, directing a forest towards that cycle from the remaining vertices and orienting any extra edges arbitrarily. From each chosen source slot take an outgoing edge. At every target slot at least one incident leaf was not taken, since the target slot has its own outgoing edge.

Route the chosen leaves upwards along the target trees within these target slots, stopping each at a distinct T vertex. In a binary tree, incoming marked leaves can all be stopped at distinct merge vertices with arc-disjoint routes provided at least one leaf is unmarked. At each merge with any arriving marks stop one, continuing the other if two arrived. Only a subtree all of whose leaves were marked can send a mark out at its top, by induction. This applies also when the slot holds a single leaf, which then cannot be marked. The stops are all at ranks below i, hence below the requested ranks.

For clarity about repeated stages, freeze the target subtrees of the entire component just handled. No future assignment will use a leaf in them, because all requests intersecting those leaves have been handled. At a later, coarser stage, treat every already frozen subtree as unmarked when routing new assignments. The orientation argument still supplies an unchosen leaf in each current target slot. Previously chosen leaves, if present, are counted as unmarked for this new routing. No new incoming mark uses a frozen subtree or a stop in it, since none starts there and target arcs only go up. This proves that all stops are distinct over the whole construction.

Prepend the descending paths from the requested S vertices to their chosen leaves. The resulting paths are arc-disjoint. At a lower T where one stops, its incoming arc reserves the cross and a possible second path through the same T uses the noncross output. In particular the prescriptions are compatible with local bijections. Run the dual construction for the other side choices.

Expand all prescribed paths and ordinary parts of Z along the suppressed arcs of Section 3. The expansions use disjoint arcs and preserve rank inequalities along each same-side path. A suppressed vertex cannot itself be selected or a stop, since both need complete pairs in one piece. Expanded paths through a suppressed vertex use the noncross input and noncross output. Thus the prescriptions are compatible even if the two members of a cut pair are in different pieces. All prescribed transitions apply to original internal arcs, since a path between internal vertices cannot run through a port.

### 4.3. Executing the prescriptions

Process actual ranks from the lowest upwards, aligning the two cherries and contracting at each step. Retain prescribed paths by following their contracted arcs, regarded as distinct leaf records whenever they join an active source to an active target. We specify these invariants.

* Keep the cycle Z with its reversed arcs as planned parent-to-parent passages until those ranks are processed.
* For each selected rank i keep two routes from Sᵢ towards Tᵢ. Initially each has just its prescribed source part ending at a stop, or just its prescribed target part starting at a stop. At its stop complete the route to run all the way from Sᵢ to Tᵢ. The completed route goes down the source forest, uses a leaf record and goes up the target forest, with all interior ranks below i. The original prescribed parts also have interior ranks below i, since their opposite ends are stops at lower ranks.
* No two prescriptions use the same ordinary arc. At ordinary vertices prescribed continuations use distinct outgoing arcs. A stop holds the right to use its cross but may give it up if its intended route can be made directly. A yet unused stop reserves the cross for its route, with no prescribed continuation on the far side of that cross.

The prescriptions concern arc incidences and joint parent records. At a contraction we identify each new record with the actual surviving leaf of those parents, choosing a bijection in case of multiplicities. This never changes the target labels or permutes existing trees.

The cycle and route prescriptions use separate incidences at a selected rank. The cycle needs the parent arcs, and the two routes use the child arcs. When both routes start on the source side, the two incoming arcs at the target side are left available for their future completions, and conversely. No other prescription needs them, since selected vertices are on Z, avoided by paths from other selections.

**Ordinary ranks.** Use any bijections extending the local prescribed continuations, charging at most two moves. Section 2 gave the disjoint-cherry operation and the common-cherry cases. To realize the alternative bypasses (h,k),(b,a) with one shared child, first promote the shared child and graft the missing one. Then promote the other original child and graft the shared one back. This costs two moves. If a prescribed cycle closes entirely at this rank, it uses the cross arc and a shared leaf, so at most one move is needed. These rules retain all prescriptions by replacing each traversed portion with its bypass. For example, a descending source portion through Sᵣ uses its parent input and a chosen child output. An ascending target portion through Tᵣ uses a child input and its parent output. If both are present, the remaining input and output can be joined through the cross. A prescribed cross instead fixes its own input and output, leaving the remaining incidences for the two parent connections.

**A source-side stop at r for i.** Its path arrives at Tᵣ by a leaf record (b,r), with b an internal rank above r. Indeed the last portion after descending from Sᵢ uses a leaf and then only increasing T arcs up to Tᵣ. When r is reached all those lower T vertices are gone. The source part cannot contain Sᵣ, since a path Sᵣ to Tᵣ in the original acyclic piece contradicts its cross arc. The same holds for the expanded paths, where r was not suppressed. Hence this record is not shared at r.

Starting at an unused incoming child arc of Tᵢ, follow a free path backwards down the target forest. As long as the current arc comes from a T vertex of rank above r, continue through a free incoming arc there. The upward output being followed is free. Thus at most one incoming arc can be reserved, including any stop using the cross. A different selected rank cannot be traversed since its upward arc belongs to its cycle. Along this backwards descent all ranks stay below i after the initial vertex.

If we reach the upward output of Tᵣ, simply send (b,r) along it. Otherwise we reach a free leaf record (u,w) entering the target path, with w above r. If u = r, send (b,r) through the cross and this free record. Both direct cases use ordinary bijections at cost at most two. In the other case u is above r. Choose local bijections routing (b,r) through the cross and respecting the other prescriptions. Interchange the outgoing end of the bypass carrying (b,r) with the end of (u,w). This gives the desired (b,w) and follows the chosen free target suffix to Tᵢ. This preserves every existing prescription because the continuation beyond the reserved cross is free. The cost of the exchange, verified just below, is at most three moves in total at r.

The dual procedure for a target-side stop starts from an unused source child of Sᵢ and follows free source arcs downwards. Its prescribed outgoing record at r is unshared, by the same acyclicity argument. It either uses a direct bypass or exchanges the incoming end of the bypass using the cross with the incoming end of a free outside record. These are again the same local exchanges below. All newly completed routes have the stated form, through lower ranks only. Each uses just one of the free incidences at the opposite side of i. Thus the procedure can be applied twice for each selected rank.

### 4.4. Checking the exchange in at most three moves

Write h,k for the parents of r. Write z for the outside leaf with record (u,w). In a move (x,y), promote the current child x and graft y at r. The following cases list the complete block of moves before contraction.

With disjoint cherries, suppose the ordinary bypasses are (h,d),(b,a),(e,k), with the middle one using the cross. Name the source children x_d and x_a by their target parents, and the target children y_b and y_e by their source parents. Use

    (x_d,z), (x_a,y_b), (z,y_e).

This gives (h,d),(u,a),(b,w),(e,k) as required. The cases permit repeated parent values, using distinct children.

With one shared child l, write x for the other source child of target parent a and y for the other target child of source parent b. The possible required replacements and their moves are

    (h,k),(u,a),(b,w)     (l,z), (x,y), (z,l)
    (h,a),(u,k),(b,w)     (x,z), (l,y), (z,l)
    (h,w),(u,a),(b,k)     (l,z), (x,l), (z,y).

These cover both ordinary bypass choices and either side of the stop. The bypass carrying an unshared incoming (b,r) or outgoing (r,a) must be the one exchanged. With two shared children there is no unshared stop record, so this case cannot occur. Each displayed move uses a current child and an outside leaf.

### 4.5. Counting the savings

At a selected rank i both completed routes are now shared records (i,i), since their interior ranks were lower. The cherries therefore coincide and contraction costs zero. It realizes the required parent-to-parent passage on Z. The two saved moves pay for at most one extra move at each of the two stops.

Each Z still saves at least one further move. The largest rank on Z is ordinary, since a reversed arc has a higher source parent and a higher target parent also on Z. Stops are disjoint from Z, including in the expanded graph. As contractions proceed, Z gives a closed trail on the surviving arcs, with the unprocessed reversed passages still marked. When its last rank is processed, the trail lies wholly at that pair, so a shared record closes it and at least one move is saved. Different pieces cannot charge this saving to the same rank, since such a closure needs its cross arc. All prescriptions across pieces have used disjoint arcs and distinct stops. This proves the simultaneous saving claim.

## 5. Putting the bounds together

Use the partition of Section 2 and set

    H(k) = 2B(k) + 2k + 1.

In each of its at most hM pieces take a topological order and cut it into consecutive blocks of H(k) vertices plus at most one shorter block. Each block separately is still an acyclic piece of width at most k. Take the c wires at each end cut as its inputs and outputs, retaining any wire simply passing through as a direct connection. The arcs cut at earlier stages remain cut.

Each full block, after suppressing at most 2k unmatched vertices, has more than B(k) complete pairs. Section 3 and monotonicity of B force a nontrivial augmented cycle there. Thus with s full blocks, Section 4 gives distance at most 2(n−2)−s. Counting the vertices of D yields

    2n−3 ≤ M−1 + (s + hM) H(k).

Write d = 2n minus the HSPR distance of our pair. We have s ≤ d−4. The separate cycle packing construction in Section 2 gives k ≤ d−2. Since h is polynomial in k, log M = O((log k)²) and H(k) = O(k² φ^k), the last count implies

    log_φ n ≤ k + O((log k)² + log d) ≤ d + O((log d)²).

If d ≥ log_φ n the desired lower bound on d already holds. Otherwise log d = O(log log n). Hence the HSPR distance is at most 2n−log_φ n+O((log log n)²) for every pair. Every HSPR path is an RSPR path. Taking diameters and combining with Section 1 proves the result.

## Reproduction

Run `python3 -I run.py`. Use `python3 -I run.py --witness` to print the two parent maps, total order and complete labelled path as one JSON line. Its SHA-256 before the line break is `362a7e71cf2eb01b3443b7ddbaa5a8902afca5dc1a65964d6cbeebafaf70887a`. The program uses exact integer operations and needs no external files. It also checks the local move blocks in Sections 2 and 4 by direct simulation with distinct names for the child identities and the outside parent positions. The general bounds are proved above, independently of the finite checks.
