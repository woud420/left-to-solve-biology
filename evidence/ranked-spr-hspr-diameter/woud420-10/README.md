# A log-log remainder and an exact million-leaf ranked SPR distance

Write Δ(n) for the HSPR or RSPR diameter and φ = (1+√5)/2. I obtain

    Δ(n) = 2n − log_φ n + O(log log n)

for both graphs. The new result is an upper bound with remainder O(log log n), improving the O((log log n)²) term in [desk candidate #2569](https://github.com/woud420/left-to-solve-biology/tree/6aa03bc4dc8b29946a39cacf83f9a8b909ed9c68/evidence/ranked-spr-hspr-diameter/woud420-9). The proof localizes the partition of a schedule of optional transpositions. It separates the contribution of large groups of strands without paying for every interval of the original partition.

Section 4 also determines the sharp leading constant for the maximum leaf count attainable by the caterpillar score method at fixed deficit. This gives an exact formula for that method on a density-one set of leaf counts, with a two-subtree construction proving the exceptional set infinite. An exact algorithm optimizes the score at every leaf count n in polynomial time in n.

The computational interval **[2097119,2097119]** is the exact distance of a labelled pair on 1,048,576 leaves in both metrics. The proposed formula gives 1,572,861. The program constructs the parent maps and a witnessing path using linear storage, then independently replays all 2,097,119 HSPR moves. This pair supplies a lower bound for the diameter.

## 1. Moves and the exact certificate

Use identifier 1−j for leaf label j and reverse index n−i for internal rank i. Write p and q for the source and target parent maps. Each is checked to have precisely the required domain, two children at every internal vertex and parents strictly above their children. The root is 1.

An HSPR move at v promotes a child x to h = p(v) and grafts the other child next to y, where y is below v and k = p(y) is above v. This gives the new parents h,k,v for x,v,y respectively. The graft edge spans v, so it lies outside the subtree at v. These are the nontrivial fixed-rank moves of [Collienne, Whidden and Gavryushkin, Theorem 2](https://pmc.ncbi.nlm.nih.gov/articles/PMC10830682/). The root has no such move.

For an arbitrary auxiliary linear order z of all identifiers let C(a,b) be the indicator that a precedes b. Score a tree by summing C(child,parent) over its edges. By transitivity,

    B(x,v,h) = C(x,v) + C(v,h) − C(x,h)

is zero or one. A move drops the score by B(x,v,h) − B(y,v,k), at most one. Thus the score gap is an HSPR distance lower bound. In RSPR one may also swap consecutive nonadjacent internal ranks. [Theorem 10 of the same paper](https://pmc.ncbi.nlm.nih.gov/articles/PMC10830682/) applies here to rooted binary trees on the same labelled leaf set, leaves all at rank zero, internal ranks distinct and increasing towards the root, with exactly the two indicated move types. A shortest RSPR path exists with all rank swaps first. For our caterpillar source every consecutive pair is adjacent, so no first swap is possible. The two distances coincide.

For the construction below take m = 21 and w = 10. It produces

    n = Σ_{j=0}^{10} binom(21,j) = 1,048,576
    source score = 2,097,130
    target score = 11.

The gap is 2,097,119. The routine stage processes ranks from the lowest upward, trying both orders of the two children whenever necessary. It indexes active vertices by their two parents. A fixed integer recurrence for breaking ties, initialized to 0 and restarted at reverse index 90 with 10355, specifies one path reproducibly. Only the resulting triples matter. Starting afresh from p, replay checks every triple on the fully labelled tree, including its spanning-edge conditions, the score drop of one and final equality to q. This verifies the matching upper bound without any assumption of completeness of the path finder.

### Lower estimate for all n

Here is the binomial construction from [desk candidate #2462](https://github.com/woud420/left-to-solve-biology/tree/7a984d7a7be3a738af5122b16dc611af71f4fe78/evidence/ranked-spr-hspr-diameter/woud420-7). Choose positive integers m,w with n ≤ Σ_{j=0}^w binom(m,j). As target internal vertices use binary words of length less than m with fewer than w left turns, taking the first n−1 in preorder. There are enough by summing binom(length,number of left turns), using the hockey-stick identity. The parent deletes the last letter. Preorder truncation keeps all ancestors. Assign increasing reverse indices by increasing depth, within each depth in reverse preorder. For the source take the chain with parent i−1 at reverse index i > 1.

Use preorder for z on internal vertices. The source scores one at each within-depth step of the chain, for at least n−1−m. The target scores zero internally. To assign the leaves, list all free child slots in decreasing preorder, with repeated parents, separately in source P and target Q. Both lists have n entries. For d = min(n,w+1) assign leaf j to P[j] and Q[j+d] with cyclic indices.

For any internal vertex v the suffix beginning there in preorder induces a forest of at most w roots. They consist of v and at most one pending right subtree per left turn on the way to v. With H vertices and r roots in this suffix, H−r internal edges use its child slots, so it has H+r free target slots. The source has at least H−1 free slots strictly after v. For j ≤ n−d, Q[j+d] therefore precedes P[j]. Otherwise at v = P[j] there would be at least j+d target slots at or after v but at most j−1 source slots strictly after it, a difference exceeding w+1. Put each leaf immediately before its source parent, breaking ties with larger labels first. All source leaf edges score one and at least n−d target leaf edges score zero. The gap is at least 2n−2−m−w.

To choose m,w, count binary words with letters of weights 1 and 2 and total weight b. Their number is F_{b+1}, by the Fibonacci recurrence with F₁ = F₂ = 1. For each possible number w of weight-two letters the count is binom(b−w,w). Excluding the single word with w = 0, some w ≥ 1 gives at least (F_{b+1}−1)/b words. For sufficiently large n one can take b = ⌈log_φ n + 2 log_φ log_φ n⌉, since F_{b+1} ≥ φ^{b−1} by induction. This gives at least n words. Put m = b−w to obtain the stated lower estimate. Candidate #2462 gives a sharper second-order term.

## 2. The pair graph and the two inputs from #2569

The rest of the proof considers an arbitrary pair. Write d for 2n minus its HSPR distance. All rank subscripts in the graph use actual ranks. We use the two statements in the next paragraphs from [#2569, Sections 2–5](https://github.com/woud420/left-to-solve-biology/blob/6aa03bc4dc8b29946a39cacf83f9a8b909ed9c68/evidence/ranked-spr-hspr-diameter/woud420-9/README.md).

Form an open directed graph with two inputs and two outputs. Each nonroot internal rank has two vertices Sᵢ,Tᵢ and a cross arc Tᵢ → Sᵢ. Direct source edges down the tree and target edges up. Join the two copies of each leaf and suppress it to form a single arc from source parent to target parent. Replace the two root incidences in the source by separate input ports and those in the target by separate output ports. An input can go directly to an output. Arcs are distinguished even when parallel. Every internal vertex has indegree and outdegree two.

**Packing bound.** If the open graph contains ν arc-disjoint directed cycles, Section 2 of #2569 gives d ≥ 4+ν. The proof aligns and contracts the lowest cherries using the arc pairings of a maximizing cycle decomposition.

**Acyclic piece bound.** Take an acyclic subgraph on internal vertices, cutting omitted arcs into ports and allowing direct input-to-output wires. If it has b input and b output wires and every retained internal vertex has two incoming and two outgoing arcs after cutting, its number of vertices is at most

    (d+1) H(b),     H(b) = O(b² φ^b).

Here one must keep the types of the original tree edges, including the ranks and the ports of every missing cross arc. To see the stated consequence of #2569 explicitly, take

    W = Σ_{a=1}^b (F_{a+2}−1),
    B(b) = W + (2W+1)(28b²+8b),
    H(b) = 2 B(b) + 2b + 1.

Every cut of a topological ordering has b wires because each vertex consumes and emits two. Divide this order into disjoint consecutive blocks of H(b) vertices with one possible shorter remainder. Keep the wires at both ends of a block as its ports, with direct wires for those passing through. In every full block at most 2b vertices lack their cross partners, one port per missing incidence. After suppressing those vertices, there are more than B(b) complete pairs. The local claim of #2569, Section 3 therefore supplies a nontrivial cycle in the augmented graph of each full block. The simultaneous saving of Section 4 applies to precisely such vertex-disjoint pieces, so there can be at most d−4 full blocks. This proves the stated bound, also when we apply it to one piece at a time from possibly overlapping partitions.

### The optional transposition schedule

Identify all four ports of the original graph to one boundary vertex, giving a balanced directed multigraph D. Let k be the largest number of arc-disjoint directed cycles in D. At most two cycles in a packing pass through the boundary vertex, so ν ≥ k−2. Hence d ≥ k+2 by the packing bound. Also, a maximum packing decomposes all arcs into k simple directed cycles. Otherwise the nonempty balanced remainder contains another cycle. In particular k ≥ 2, as each vertex has two outgoing arcs.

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

### Acyclic components

In one final interval, take the vertices whose gates belong to one component. Keep the uncut arcs between them. All other incident arcs become ports, including each cut arc even if both endpoints are in the piece. Every participating strand contributes exactly one input and one output. Indeed its visits to the interval are consecutive along the strand by the topological order, and all its visits there must belong to this component. Thus each nonempty piece has 2 ≤ c ≤ k ports in each direction.

This description applies in any interval avoiding the boundary vertex, regardless of how the interval was obtained. All missing cross arcs have their individual ports, and every other retained internal arc has its original type. Thus the acyclic piece bound applies with b = c.

## 3. Localizing the transposition partition

We improve the counting argument of #2569 by using a different partition for each large group of strands. We no longer need to sum over the full number of deep intervals when counting their largest components.

A strand has one of k colors, its cycle of π. For a schedule interval I, let E(I) be the undirected graph of gates in I and A(I) the graph of transpositions available in I. Both graphs have the strands as vertices, with an edge for the two endpoints of a gate or available transposition respectively. We always have E(I) contained in A(I). No edge of the latter joins two strands of the same color.

### 3.1. Clusters of large cliques

Set aside the boundary vertex and first apply just three levels of the ordinary marking partition. At each resulting interval I, vertices at positive distance at most eight in A(I) have different colors. Indeed the doubling proof also works with available transpositions at the bottom level instead of single gates. Every such pair has its transposition available in the original schedule. There are polynomially many intervals I and marked vertices in this initial partition because h is polynomial in k.

Inside a fixed I, consider for now another L = ⌈log₂ k⌉ ordinary marking levels. An E-component of a final interval has at most k vertices by Section 2. Moreover it is a clique in A(I) by the doubling argument applied to any path in that component. The number of these components and of newly marked positions is at most

    R = (h+1) (1 + h(h−1))^L.

Put δ = ⌈log_φ R⌉+1. Then δ = O((log k)²). We can assume δ < k/3, the bounded values of k being handled separately below. Call one of the cliques large if its size is at least k−δ. By the individual bound, the total contribution of all smaller components and newly marked positions is at most

    R + O((d+1) k² R φ^{k−δ}) = O((d+1) k² φ^k).

To count the large components without this factor R, group their cliques by intersection. Any two intersecting large cliques have union of diameter at most two in A(I), hence at most k vertices by the color condition. Intersection is transitive among the large cliques. If C and F both meet D, each misses at most δ of D's vertices, so they cannot miss one another since |D| ≥ k−δ > 2δ.

Let K be the union in one resulting class. There are at most h classes, their unions being disjoint. The diameter of K in A(I) is at most two. Let N consist of the vertices outside K adjacent to K in A(I), and let Q consist of all vertices outside K at distance at most two from K in A(I). The diameter of K together with Q is at most six. Thus

    |K| + |Q| ≤ k,    |Q| ≤ δ.

### 3.2. A partition rooted at N

For this fixed K use only exterior gates, those with both ends outside K. For any J within I let A₀(J) be its graph of transpositions available using just exterior gates. We work in the original time coordinates, so an interval always contains all positions between its ends, including the ignored ones.

Start a new recursion at (I,N). For a node (X,U), mark earliest possible ends and latest possible starts of realizations in X for all transpositions in A₀(X) incident with U. For each unmarked child interval Y, use the new root set

    U' = U ∪ {v : v has a neighbor in U in A₀(Y)}.

All marked transpositions throughout this recursion have both ends in Q. Here is the proof. A member u of the current root set is obtained from some u₀ in N by a sequence of additions u₁,…,u_j = u. Each (u_{a−1},u_a) was available in the child where u_a was added and was marked in its parent. Hence a realization exists on either side of that child inside its parent. We can take the chain of additions without repeated vertices by tracing the first introduction of each member back to the starting set. Given any available exterior (u,v) at the current node, if v is new to this chain, conjugate it by those earlier pairs, working outwards. At each step the transposition already realized is inside the child and the two conjugating copies are on opposite sides of that child. This gives (u₀,v) in A₀(I). If v is itself on the chain, apply the argument to the shorter chain ending on its first occurrence, starting with the last adding transposition, or just note v belongs to N if it is the starting vertex. The same argument includes every member of the root set in N or its neighborhood in A₀(I). All these vertices lie in Q by definition.

In particular a split marks at most δ(δ−1) positions. Apply L₀ = ⌈log₂ δ⌉ levels, producing at most

    (1+δ(δ−1))^{L₀} = exp(O((log δ)²))

final intervals and at most that many marked positions. Empty root sets and intervals cause no difficulty.

**Rooted doubling.** Take a node (X,U) with j further levels and one of its final descendant intervals Y. For any simple path of exterior gates of Y of positive length at most 2^j starting at u in U, the transposition between its endpoints belongs to A₀(X).

For zero levels this is immediate. Consider the child W of X containing Y. Shorter paths of length at most 2^{j−1} are already covered since U is contained in the child's root set. For a longer path choose a midpoint v so that both parts have positive length at most 2^{j−1}. Induction gives (u,v) in A₀(W). By the definition of the child's root set this puts v in that root set. Induction on the second part gives (v,w) in A₀(W), where w is the final endpoint. The transposition (u,v) was marked at X, so use copies before and after W to conjugate (v,w). This proves the claim.

### 3.3. Counting the large components

In any final interval Y of the rooted recursion, consider vertices outside K connected to K by gates in Y. Each is reachable in the exterior gate graph from N, by starting after the last vertex of K along a connecting path. All these vertices are in Q. Otherwise a shortest path from N to outside Q has length at most |Q| ≤ δ, with every vertex before the last in Q, and rooted doubling puts the last vertex in Q as well.

Consequently the components of E(Y) meeting K use altogether at most |K|+|Q| ≤ k strands. In particular they have at most k components and each is bounded individually by (d+1) H(k) vertices. This counts all gates internal to K in Y. We also count the marked positions of this partition. Since δ = O((log k)²), we have exp(O((log δ)²)) = k^{o(1)}. Summing over the at most h classes and the polynomially many initial intervals, the total number of gates in the original schedule satisfies

    2n−3 ≤ (d+1) k^{O(1)} φ^k.

For bounded k the same inequality follows by using just the original ordinary partition and its individual component estimates. All constants are independent of the tree pair. Since k ≤ d, we have log_φ n ≤ d + O(log d), giving

    distance ≤ 2n − log_φ n + O(log log n).

As before the same upper bound holds for RSPR and hence for both diameters.


## 4. Sharp capacity of a caterpillar ascent score

This additional result concerns the best lower bound from a single ascent score with a caterpillar source. It gives a closed threshold formula for a set of leaf counts of natural density one and a polynomial algorithm for all leaf counts. It also gives a sharp constant in the leaf capacity, refining the constant-factor estimate of [#2462](https://github.com/woud420/left-to-solve-biology/tree/7a984d7a7be3a738af5122b16dc611af71f4fe78/evidence/ranked-spr-hspr-diameter/woud420-7).

For integers t ≥ 2 let K(t) be the largest number n of leaves for which the score gap can reach at least 2n−2−t. Maximize over the source chain, all target trees and all auxiliary orders. For positive integers m,w set

    A(m,w) = Σ_{i=0}^w binom(m,i),     Z(t) = max_{m+w=t} A(m,w).

With a = φ^(−1) and ρ = φ^(−2) = 1−a, the result is

    K(t) = C φ^t / √t · (1 + O(log t / t)),
    C = (1−a)^(−1) √((1+ρ)/(2πρ(1−ρ))).

Section 1 realizes every n from 2 to Z(t) with deficit at most t. The proof below shows Z(t) itself has this asymptotic with error O(1/t) inside the parentheses. Thus, except on a set of density zero, the **exact maximum gap** on n leaves from such a source is

    2n−2−min{t ≥ 2 : Z(t) ≥ n}.

This is an optimality statement for the score method. We give no corresponding restriction on other ways of obtaining distance lower bounds.

### A weighted inequality for terminal vertices

Take any finite rooted tree of maximum outdegree two with its vertices totally ordered in an arbitrary way. Call a parent-to-child edge forward if the parent occurs first and backward otherwise. Let b count backward edges. At any cut let P be the sum of outdegree minus one over the vertices before the cut. Write P(v) for the cut just before v. Let h(v) count forward edges on the path from the root to v, and define

    e(v) = h(v) + b + P(v).

Then, summing over vertices of outdegree zero,

    Σ_v a^{e(v)} ≤ 1.

Here is a proof by reduction. A one-vertex tree gives equality. Take a deepest nonterminal vertex u, so its children are terminal. Replace u and its children by one terminal in the place of one of those children, retaining the incoming edge of u if it has one.

For a specified child x let E_x be the exponent of the replacement if positioned at x. In comparing x's old exponent with E_x, the incoming edge of u contributes exactly one in either order, once through h or through b. The only other changes are the child edges and the local contribution to P. For a single child x we get e(x) = E_x + 1. For two children x,y with x first we get

    order       e(x)−E_x     e(y)−E_y
    u,x,y            2             1
    x,u,y            1             2
    x,y,u            2             1.

The contribution of the two children is at most the larger of the two possible replacement weights, by a + a² = 1. Choose the larger.

Every outside terminal keeps or increases its weight. To check this let r count the children visited before u. Removing the child edges reduces b by r. The incoming edge of u can add at most one to b, and only when the chosen child preceded u. With a single child the local contribution to P at outside terminals is unchanged. With two children, if r = 0 the new local contribution never exceeds the old. For r = 1 and the earlier child chosen, the same holds. For r = 1 and the later child chosen, the contribution can increase by one but the full decrease of one in b is then available. If r = 2 the increase is at most one and the decrease in b is at least one. Thus no outside exponent increases. This proves the weighted inequality by induction.

### Budgets on the target's internal tree

Return to a caterpillar score on n leaves. Use the reverse indices from Section 1, with N = n−1 the lowest internal vertex. Rotate the total order so that N comes first. This does not change the gap, since each vertex has the same numbers of child and parent incidences in both endpoint trees. Each rotation moving one item past all the others changes the two scores by the same amount.

On the internal vertices alone, partition the chain sequence 1,…,N into m maximal decreasing runs in the auxiliary order. Let T be the target tree restricted to its internal vertices, with their induced auxiliary order. Use b,h,P as in the weighted inequality. A forward edge has endpoints in strictly increasing run numbers, since the parent has smaller reverse index. Let d be n minus the contribution of all leaves to the gap. The actual deficit is

    t₀ = m−1 + b + d ≤ t.

For any cut before a nonempty suffix of the order on T, write

    f = 1 + b + P.

If that suffix contains s vertices it has s+1+P free target child slots, by summing two minus the outdegree on T. Only s−1 source child slots are strictly after its first vertex, because only N has an extra slot on the source side and N comes first in the order. For a leaf to contribute one, its target parent must precede its source parent. Therefore d ≥ 2+P. This proves f ≤ t₀−m throughout.

A useful interpretation for any ordered tree is that f counts roots left in the suffix after deleting all backward edges, plus backward edges whose parents have already been processed. Indeed both descriptions start at 1+b, and processing a vertex changes either by its outdegree minus one. In particular f ≥ 1 for a nonempty suffix, and f = b at the end.

Consider any rooted subtree Y of T, with root v at ordinary depth l in T. Use f_Y for its own version of f in the induced order, and W_Y for its maximum over nonempty suffixes. At every cut with some vertex of Y remaining we have

    f − f_Y ≥ l − h(v).

To see this, sum contributions outside Y along the l ancestor steps. Each step contributes the indicator of a backward edge on the path to v. At a unary parent there is no further contribution. At a binary parent u with other subtree D, the additional term is

    [edge to D is backward] + f_D − [u is still unprocessed].

This is nonnegative. If u is unprocessed and the edge to D is forward, its child there is still unprocessed and f_D ≥ 1. This proves the inequality and thus

    (m−h(v)) + W_Y ≤ t₀−l.

Deleting the backward edges within Y gives a forest of height at most m−h(v), counting vertices along a path. Indeed the run number at v is at least 1+h(v), all descendants have at least that run number and each forward edge increases it. Every suffix has at most W_Y roots in the forest.

We use the following elementary counting bound from #2462. A rooted binary tree of height at most M in a parent-first order having at most w roots in each suffix has at most A(M,w)−1 vertices. For two children, the subtree completed first has at most w−1 roots in each of its own nonempty suffixes, since some vertex in the other subtree still remains at the corresponding cut. Use w for the other subtree and combine by Pascal's identity. This also covers one child or none, with zero capacity if M or w is zero. For a forest, sort the components by completion. Each later component contributes an additional root while an earlier one is still unfinished. Hence

    |Y| ≤ Σ_{j=1}^{W_Y} (A(m−h(v),j)−1) = O(φ^{t₀−l}).

For the last estimate A(M,j) ≤ φ^{M+j} follows by summing binom(M,i) φ^(−M−i) over i ≤ j and using the binomial theorem. The sum over j is geometric. In particular the full tree is finite in size for fixed deficit.

### The binomial constant

Uniformly for M+w=u tending to infinity,

    A(M,w) ≤ C φ^u / √u · (1+O(1/u)).

There is equality up to the stated error for M nearest to u/(1+ρ). To check this let

    p_i = binom(M,i) φ^(−M−i),

the binomial probabilities with M trials and success probability ρ. Write K₀ = √((1+ρ)/(2πρ(1−ρ))). We first have, for i ≤ M,

    p_i ≤ K₀ / √(M+i) · (1+O(1/M)).

Indeed on any closed central interval in (0,1) around ρ, Stirling's formula with relative error O(1/M) gives, for x = i/M,

    √(M+i) p_i =
       √((1+x)/(2πx(1−x))) exp(−M D(x)) (1+O(1/M)),
    D(x) = x log(x/ρ) + (1−x) log((1−x)/(1−ρ)).

Here the logs are natural. The log of the prefactor differs from its value at ρ by O(|x−ρ|), while D(x) ≥ 2(x−ρ)² by D''(x) ≥ 4 and vanishing value and derivative at ρ. Completing the square gives the desired uniform upper bound. Outside a fixed central interval the individual probabilities are O(1/M) by Chebyshev's inequality, which suffices.

Now A(M,w) φ^(−u) = Σ_{j=0}^w a^j p_{w−j}, with probabilities beyond M taken as zero. For j ≤ u/2, a nonzero term has M ≥ u/4 and the bound just proved gives K₀/√u times a factor at most 1+O((j+1)/u). The rest of the geometric tail is exponentially small. For M nearest u/(1+ρ), we have w = ρM + O(1), so the same Stirling calculation gives a factor 1+O((j+1)²/u) in both directions for j ≤ u^{1/3}. This suffices for the lower estimate, since the remaining geometric tail is negligible. Summing gives the constant C = K₀/(1−a).

### Combining the subtrees

Assume first that t₀ is large. Cut T at depth L = ⌈3 log_φ t₀⌉. There are O(2^L) shallow vertices, polynomial in t₀. At most b ≤ t₀ subtrees rooted at depth L contain a backward edge internally. By the coarse forest estimate, these contribute only O(t₀ φ^{t₀−L}) in total.

For each of the remaining subtrees Y rooted at v, all its internal edges are forward. Hence the single-tree estimate gives

    |Y| ≤ A(m−h(v), W_Y)−1.

Replace every depth-L subtree by one terminal vertex to form an ordered tree T'. For each forward-only Y, place its representative v' at a vertex of Y just before which f_Y attains W_Y. For each of the other subtrees choose its own root as the position. Let e'(v') denote the exponent in the weighted inequality on T'.

We claim

    h(v) + t₀−m − W_Y ≥ e'(v').

Indeed take the original cut just before Y's chosen representative. We have t₀−m ≥ f there. In h(v)+f−f_Y the contribution of the incoming edge to Y is unchanged by representing it at a later position, since it contributes one through either h or the backward edge count. For any other collapsed subtree D, its own contribution b_D + P_D is at least zero if D is unfinished and at least −1 if finished. Thus replacing it by a terminal can only decrease that contribution at this cut. If the representative of D is still ahead, then D was unfinished. The incoming edge to D cannot newly become backward. The representative is either its root or a later vertex, since each forward-only subtree has its root first. The comparison now gives exactly the claimed inequality.

Consequently Y has total binomial budget at most t₀−e'(v'). The exponent is nonnegative by the ancestor argument applied to a terminal. For e'(v') ≤ 8 log_φ t₀ the binomial estimate gives

    |Y| ≤ (C φ^{t₀}/√t₀) a^{e'(v')} (1+O(log t₀/t₀)).

If the actual budget is smaller, we may increase M until its sum with w reaches the upper budget since A is nondecreasing in M. For larger exponents use merely |Y| ≤ φ^{t₀−e'(v')}. There are at most 2^L = O(t₀^{3 log_φ 2}) representatives, so this tail is negligible compared with φ^{t₀}/t₀². The weighted inequality on T' sums the displayed main terms with total weight at most one. This proves the stated upper estimate for N and also for n=N+1. Replacing t₀ by t preserves the upper estimate, by eventual monotonicity of φ^t/√t times 1+K log t/t for any fixed K and the finite bound for smaller t₀.

Finally the counts not decided exactly by Z(t) lie in the union of integer intervals Z(t) < n ≤ K(t). Their lengths are O(Z(t) log t/t) for large t. Since Z(t+1)/Z(t) tends to φ > 1, the sum of these lengths through the last Z(t) below any cutoff is little-oh of that cutoff, proving the density assertion.

### An infinite family beyond the binomial thresholds

The exceptional set in the density statement is infinite. In fact, for any m,w ≥ 2, define

    J(m,w) = A(m,w−1) + A(m−1,w−1).

Then K(m+w) ≥ J(m,w). For example, J(6,4)=68 while Z(10)=64. This gives the same improved general lower bound for both graph diameters at these leaf counts by the caterpillar argument.

For the construction make two target internal subtrees by the word rule of Section 1, taking the full word sets for (m,w−1) and (m−1,w−1). Join their roots to a new root. Put the vertices of the first subtree in preorder, then the new root, then the second subtree in preorder. Use this order on internal vertices as the auxiliary order. Assign level one to the new root and the first subtree's root, and level two to the second subtree's root. Increase level by one along each edge within a subtree. Number the vertices by increasing level with decreasing auxiliary order within each level. This is a valid reverse indexing, with the new root first. Take the source chain as in Section 1.

There are J(m,w)−1 internal vertices, at most m levels and exactly one backward target edge. Thus the source has at most m−1 nonascending internal edges and the target has one ascending internal edge. In each of the two subtrees the pressure f is at most w−1 by the preorder suffix argument of Section 1. For the whole tree f = 2+P. During the processing of either subtree it is one plus the local f, because the contribution −1 from a completed first subtree cancels the +1 from the new root before the second subtree starts. Just before the new root, f is one. Hence 2+P ≤ w at every required cut.

As before, a suffix of s vertices has s+1+P target leaf slots, and there are at least s−1 source slots strictly after the suffix's first vertex. Their difference is at most w. Pair the two decreasing slot lists by a shift of min(w,n) as in Section 1 and put leaves immediately before their source parents. This gives leaf deficit at most w, proving the bound.

To see strict improvement infinitely often, let M ≥ 5 be prime and define

    R(M,j) = A(M,j−2) / binom(M,j),    1 ≤ j ≤ M,

using A(M,r)=0 for r<0. The ratios increase strictly with j. In the numerator, pair each term binom(M,j−l), l ≥ 2, with the denominator. Its quotient is the product for h=0,…,l−1 of (j−h)/(M−j+h+1), increasing in j and decreasing in M. For 2 ≤ j < M the numerator is 1 modulo M and the denominator is 0 modulo M, so equality to one is impossible. The endpoints are zero and greater than one. Choose q with R(M,q) < 1 < R(M,q+1).

Set m=M+1, w=q+1 and t=m+w. Pascal's identity gives

    J(m,w) − A(m,w) = A(M,q−1) − binom(M,q+1) > 0,
    J(m,w) − A(m+1,w−1) = binom(M,q) − A(M,q−2) > 0.

These two adjacent binomial values include the old maximum Z(t). Indeed for 1 ≤ r < t−1 and s=t−r the forward difference in A(r,t−r) is

    A(r+1,s−1) − A(r,s) = A(r,s−2) − binom(r,s).

It is nonnegative for s > r. For s ≤ r its sign is that of R(r,s)−1, which decreases with r at fixed t. At r=m−1 the difference is positive, either directly or by R(M,q+2)>1 when defined. At r=m+1 it is negative by R(M+2,q)<1. Thus J(m,w)>Z(t).

Primes of unbounded size give unbounded t. Since Z(t+1)/Z(t) tends to φ and K(t)/Z(t) tends to one, all sufficiently large examples satisfy

    K(t−1) < Z(t) < J(m,w) ≤ K(t) < Z(t+1).

So the exact optimum score deficit at n=J(m,w) is t even though the original binomial formula would give t+1.

### An exact polynomial algorithm for the best caterpillar score

The exceptional sizes can also be decided. For every n ≥ 2 the maximum score gap with a caterpillar source is

    2n−2−min{t ≥ 2 : K(t) ≥ n}.

We show how to compute the minimum in polynomial time in n. For example, K(10) = 72, exceeding both 64 from the binomial formula and 68 from J(6,4).

First, the following condition is necessary and sufficient to attain deficit at most t on n leaves. Choose positive integers m+w=t. Take a rooted tree T on N=n−1 vertices of outdegree at most two and any total order of these vertices. Use b,P,f as above. Assign each vertex a level in {1,…,m}. Require both of the following.

* Levels are nondecreasing from parent to child and strictly increase on forward edges.
* At every cut before a vertex, f = 1+b+P ≤ w.

Necessity follows from the earlier budget argument, using run numbers as levels and w=t−m. In particular the initial cut gives b ≤ w−1, and no actual deficit can be smaller than two.

Conversely, give the vertices increasing reverse indices by level, breaking ties in **decreasing** order of position. This numbers the parent before the child along each target edge, since an edge within a level must be backward. Thus the root gets index one. The source chain misses at most m−1 internal score contributions, one per change of level, and the internal target score is b. A suffix of s vertices has s+1+P free target leaf slots and there are at least s−1 source slots strictly after its first vertex, even if N is no longer first. The difference is at most 2+P ≤ w+1−b. Use the slot pairing of Section 1 with shift min(n,w+1−b) and put the leaves immediately before their source parents. The total deficit is at most

    (m−1) + b + (w+1−b) = t.

The condition remains feasible when decreasing N by one, for N ≥ 2. Delete a nonroot terminal of T and restrict the levels and order. Its parent's contribution to P drops by one and the terminal's contribution of −1 disappears. If the parent came first, P never increases at a surviving vertex. In the other case, any increase of one is offset by the decrease of one in b. Thus feasibility holds at every smaller positive N. This proves the formula above once K(t) is known.

For given m,w and 0 ≤ b < w, we compute the maximum feasible N as the length of a longest accepted path in a finite directed graph. Emit one vertex per step, in the total order of T. A state consists of two multisets of levels and two counters.

* F records the parent levels of promised forward edges still waiting for their children.
* B records the levels of children already emitted that still need their parents.
* c counts all backward edges announced so far, including those already completed. The bit r records whether the root has been designated.

Start with empty multisets and zero counters. At every state we can recover

    f = 1+b+|F|−|B|−r.

Indeed, after i steps there are i−|B|−r edges with both endpoints emitted. Adding |F| counts the sum of outdegrees of the emitted vertices. Subtract i to obtain P.

From a cut with 1 ≤ f ≤ w, emit a vertex of any level l in {1,…,m}. Choose exactly one of three parent decisions.

1. Designate the root if r=0, setting r=1.
2. Discharge an entry of F strictly smaller than l.
3. Announce a backward edge if c < b, incrementing c.

Choose x entries of the **old** B with levels at least l to become children of this vertex and remove them. Add y copies of l to F to reserve its other internal child edges. Here x,y are nonnegative with x+y ≤ 2 and y=0 if l=m. In case 3 also put l into B for the newly emitted vertex. Keep the transition only if the new f, equal to the old value plus x+y−1, is at most w. Accept at any state with empty F,B and c=b, r=1, including when the final f=b is zero.

Every feasible ordered tree has such a path. Conversely, along an accepted path, give the multiset entries distinct identities as they arrive, using any eligible identity of the indicated level when discharging an entry. Each nonroot has exactly one parent and all vertices have at most two children. A directed cycle is impossible, since levels would have to be constant around it, forcing strictly decreasing positions all the way around. Thus every vertex connects to the unique root. The recovered values of f verify the required cuts. This proves exactness, with K(t) equal to one plus the largest accepted length over all the parameter choices.

The state graph is acyclic. The counters c,r never decrease. While both remain fixed, |B| never increases. With all three fixed, every step removes one entry of F and adds at most two entries at strictly higher levels, strictly decreasing

    Σ_{j in F} 3^{m−j}.

We have |B| ≤ b and |F| ≤ f ≤ w. A multiset of at most w elements of {1,…,m} has binom(m+w,m) ≤ 2^t possibilities by counting multiplicities with one slack variable. This gives at most 4^t times a polynomial in t states, counting all parameters. Each state has polynomially many transitions, choosing at most three old entries. Longest paths to acceptance can be found by dynamic programming in reverse topological order. All path lengths fit in O(t) bits by the state bound. Thus K(t) is computable in 4^t times a polynomial in t bit operations using indexed tables, for example indexing each multiset by the binary word of its multiplicities separated by dividers and padded with the slack multiplicity.

By the capacity asymptotic, testing t=2,3,… until K(t) ≥ n stops at t = log_φ n + O(log log n). The total cost is polynomial in n. Recording the maximizing decisions and deleting terminals as needed also constructs a witnessing pair and order. The algorithm optimizes a single caterpillar score, without asserting that every distance or diameter equals such a score.

## Reproduction

Run `python3 -I run.py`. The program checks the rooted partition on 10,203 finite schedules. It computes all optional subword products directly, checks the bound on the marked pairs throughout the recursion and verifies the rooted doubling conclusion at every node. These are all words of length seven on the pairs of three strands and of length five on the pairs of four strands, plus 240 deterministic words of length 65 using four through six strands. The general proof is independent of these examples.

The checker also verifies the weighted terminal inequality on all 273,351 orders of rooted ordered trees of at most seven vertices and outdegree at most two. A unary child has only one position in this enumeration. It expands powers of 1/φ in the basis (1,1/φ) and compares quadratic numbers by signs and integer squares. It tests the two-subtree construction for the first six primes at least five, through 433,716 leaves.

The exact algorithm uses memoized recursion for t=2 through 10 and verifies the capacities 2, 3, 5, 8, 12, 19, 30, 46, 72. An independent check enumerates all 203,580 combinations of reverse-index target parent maps and internal orders with N first for n=2 through 8. For each it finds the greatest possible leaf contribution by scanning the source slots in increasing order, matching the earliest still available target slot if strictly earlier than the source slot. If no slot fits, this source slot cannot contribute one. Otherwise an optimum can use that earliest target, by exchanging with a later source if needed. This greedy count is attainable by pairing all remaining slots arbitrarily and placing each leaf just before its source parent. The resulting optimum deficits agree with the capacity algorithm for each n.

The large witness uses arrays with negative indexing for leaves. The arrays store the vertex identifiers in order 0,1,…,n−1,1−n,…,−1. The calculated score, all path choices and replay operations are exact integers. The fixed-width arrays store only identifiers, positions or the sentinel n, each of absolute value below 2n. The SHA-256 of the concatenated source, target, position and flattened move arrays in little-endian signed 32-bit form is `246f377943baeb9360a4e93cad7081256a4b111978c5c4167018f92628608d8d`. The root's two parent entries are zero.

To print the full witness use `python3 -I run.py --witness`. Vertex lines give identifier, source parent, target parent and auxiliary position. Move lines give v,x,y as in Section 1. No external data files are used.
