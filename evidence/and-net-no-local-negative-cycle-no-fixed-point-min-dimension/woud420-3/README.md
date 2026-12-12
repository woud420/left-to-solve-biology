# And-nets without fixed points or local negative cycles need at least eleven vertices

I obtain **11 ≤ d_∧ ≤ 12**. The checker excludes dimensions through ten, starting with the published general-map result through five and using an exhaustive search up to isomorphism. It also checks the explicit twelve-dimensional example of [Ruet, Theorem A](https://arxiv.org/abs/1512.01573). Dimension eleven remains open here.

The new step is a finite selection lemma for eliminating up to five vertices with only negative outgoing arcs. It forces at least six vertices to send positive arcs and sharply reduces the conflict-graph search. The accompanying Python replay requires no external solver or proof files.

This builds on my [candidate #2625](https://github.com/woud420/left-to-solve-biology/tree/59b0d72159f118b7470bee992c6fcb41930b3823/evidence/and-net-no-local-negative-cycle-no-fixed-point-min-dimension/woud420-2) through dimension nine, [RossRichardson's PR #246](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/246), [PR #168](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/168) and [PR #51](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/51). RossRichardson already reported external SAT exclusions through dimension ten on the [problem board](https://lefttosolve.com/biology/p/and-net-no-local-negative-cycle-no-fixed-point-min-dimension), note #1967. My note #2660 reported a slower native check. This contribution gives a different structural argument and a single bounded Python verification of that lower bound. Notes #2184 and #2382 studied restricted architectures. The present search allows arbitrary mixed inputs.

## 1. Minimality and the two signs

Work with a minimum counterexample. We may include constant zero among the allowed rows. Indeed a coordinate fixed at its constant value can be deleted, iterating until no such rows remain. Fixed points extend and the local interaction graphs after restriction are the induced graphs on the remaining coordinates. The empty network has a fixed point. More generally, no proper coordinate face can be invariant, including a singleton. Restricting even to a noninvariant face and solving for its free coordinates always has a solution if at least one coordinate is clamped, by minimality.

A signed interaction from a literal in a conjunction is active exactly when all **other** literals of that row hold. No row is empty or constant. A positive loop gives an invariant zero coordinate, and a negative loop is locally active with the other literals satisfied. A cycle of positive arcs gives an invariant face by setting its vertices to zero. Thus positive arcs form a directed acyclic graph.

Here are the normalizations from #246 with their justification. Unary rows cannot form a directed cycle. All its interactions would always be active, so its sign would have to be positive. Its rows could then be satisfied around the cycle, giving an invariant face. In parent-first order complement unary coordinates as necessary to make their literals positive. Complementation of this kind preserves the class of conjunctions. Under this conjugation fixed points correspond and each arc sign is multiplied by the endpoint signs, preserving every local cycle sign.

Each variable must have a negative outgoing arc. Otherwise substitute its defining row into all its users. The result consists of conjunctions after merging equal literals and replacing contradictory rows by zero. Fixed points correspond. Any local negative cycle in the smaller network would lift to a negative closed walk in one original local graph. To see this for a deleted variable v set v to one. A used literal already present directly lifts by its direct edge, since all other required literals are true. A literal supplied only by the substitution lifts through v, since the other literals of v and the other inputs of its user are true. The arc signs multiply to the right sign. A negative closed walk contains a negative simple cycle, by splitting at repeated vertices. This contradicts minimality. The same argument works if v is unary and all its uses are negative, now substituting its complemented literal into the users and setting v to zero for the lift. Thus a unary row must have a positive outgoing arc too.

Write p < v for a strict positive ancestor, and L(v) for the ancestors including v. A **sink** in this proof means a maximal element of this positive order. Every sink and every vertex without positive parents has at least two inputs.

### A supply of positive arcs

We will need the following condition for each vertex v.

> Some positive arc has both ends outside L(v).

Clamp v to zero and take a solution S on the remaining rows. Its row v must give one. All strict ancestors have value one at S, recursively by their equations. Start a second partial assignment with v now fixed at one, retaining the values from S at all other vertices. Free one retained vertex y at a time whenever its row can differ from its retained value for some assignment of the already free vertices. Stop when a vertex of L(v) other than v or a negative input to a row of L(v) is first freed. Until then row v stays satisfied. If no such vertex is ever freed, continuing until stuck gives an invariant proper face, impossible.

Trace back from the last vertex freed. At each freed y choose an input causing the change, from v or an earlier freed vertex. For an originally true row choose a literal made false. For an originally false row choose any originally false literal, since all must become true. In either case the arc sign is positive if the changes agree in direction, negative otherwise. The indices decrease strictly until reaching v. The forward path thus starts with the change 0 to 1 at v. It ends either at a strict ancestor changing from one to zero or at a negative input to L(v) changing from zero to one. Close the path by positive arcs to v in the first case, and by that negative arc followed by positive arcs to v in the second. No earlier freed vertex is in L(v). This is a negative cycle.

Every row on this cycle needs its side literals, meaning all inputs except the selected predecessor, to be true for the cycle to be local. Along the traced part, each originally false row can have its side literals satisfied with v equal to one and all previously unfreed values retained, by the freeing test. For an originally true row use S for all other coordinates, choosing v as its predecessor if v is a negative input. It cannot have a positive input from v since v was zero. Thus its side literals too can be met with v equal to one. At each step all strict ancestors of v and all negative inputs to L(v) were still retained before that step. The closing rows have their side literals true at S. None uses v, since positive cycles and negative arcs within L(v) are impossible as shown just below. Therefore all the side requirements involving L(v) or any negative input to L(v) agree, and no conflict uses a closing row. Since a local negative cycle is excluded, some variable must be required with both signs on the traced part. Its positive occurrence proves the stated condition.

To justify the fact about L(v), at S all rows in L(v) give one, so no strict ancestor can inhibit any of them. If v itself inhibits one of them, close this arc by a positive path to v. All these rows already give one at S, making the whole negative cycle local. This is impossible. In particular v itself cannot be the negative input in the stopping test.

Applying the condition with v equal to a putative sole positive source or sole positive target shows that at least two different vertices send positive arcs and at least two receive them.

### Reducing to five general Boolean coordinates

**Lemma.** In a minimum counterexample of dimension at most ten, at least **six different vertices send positive arcs**.

We use the published five-dimensional result for general Boolean maps [Tonello, Farcot and Chaouiya, Section 3.4](https://arxiv.org/pdf/1803.02095#page=8). In dimensions at most five, absence of local negative cycles implies existence of a fixed point. Indeed, without fixed points a terminal strongly connected component in the finite asynchronous graph would be a cyclic attractor. This small-dimension theorem, also used as the starting bound in the problem, is an external input. Its SAT proof is not part of this replay.

Suppose instead that at most five vertices send positive arcs in dimension n with 6 ≤ n ≤ 10. Retain a set R of exactly five coordinates including all senders of positive arcs. The remaining C, of size one to five, are used **only negatively**. They are sinks of the positive order. We will solve their equations as a function of the retained bits, with a simultaneous choice across assignments. A reduced interaction will then correspond to a walk of the same sign in a single original local graph.

For an assignment p on R call a row i ready if it gives one at (p,0), with all C bits off. Write A(p) for the ready rows in C. In the directed graph on C given by its internal inhibitory arcs, keep only arcs between vertices that can be ready together at some p. Call this graph H, writing H(S) for the union of out-neighbors of members of S.

* In the induced graph on A(p), every arc of H is active at (p,0). In fact any internal inhibition into a ready row is active there. Thus H[A(p)] contains no directed odd cycle.
* H is loopless and contains no directed triangle, even across different assignments. The three pairs on such a triangle could all be ready together pairwise. Each readiness condition is a conjunction of literals on R. Pairwise consistency implies joint consistency, giving a forbidden local negative triangle.

**Finite selection rule.** For each loopless directed triangle-free H on at most five vertices, consider all subsets A whose induced graph has no directed odd cycle. The program constructs a single function K on these subsets such that

    K(A) = A ∖ H(K(A)).

In addition, for every ordered pair A,B of these subsets, initialize

    P = B ∖ A,    M = A ∖ B.

Repeatedly add A ∩ H(M) to P and A ∩ H(P) to M until stable, keeping all previous memberships. The sets may overlap. The required trace property is

    K(B) ∖ K(A) ⊆ P,    K(A) ∖ K(B) ⊆ M.

Here is the finite proof implemented in the program. Enumerate every choice of outgoing masks without self-loops, sorting the vertices by nondecreasing outdegree by a simultaneous permutation. Reject directed triangles. After accepting a template skip its relabelings, generated explicitly using every permutation. This leaves 1, 3, 12, 99 and 1,596 templates respectively. Testing whether a vertex can return to itself in an odd number of steps up through the order of the graph detects exactly the forbidden subsets, since a negative closed walk contains a negative simple cycle.

For each remaining subset list every K satisfying its equation, then search by assigning one subset at a time and testing both trace directions against every earlier assignment. The search must produce a complete table on each template. Recheck all equations and all ordered trace conditions by directly propagating over individual outgoing masks. At most 2|C| strict growth steps are possible. There are 1,631,028 ordered pairs checked across the five-vertex templates alone. A permutation of a template transports such a table to the same graph with any other names.

**Lifting the reduced graph.** Put k(p) equal to the indicator of K(A(p)). The equations on C hold at (p,k(p)). Indeed no unready row can give one and every selected inhibitor of a ready row is itself ready, so only edges retained in H matter. Define a general Boolean map on R by

    g(p) = f_R(p,k(p)).

A fixed point of g would extend to one of f. We now prove that every local graph of g lacks a negative cycle.

Fix p. Flip a retained coordinate j, obtaining p′. Interpret a plus sign on a changed output as an increase and a minus sign as a decrease. The sign of the local arc from j to that output is the sign of the output change divided by the sign of the input change. Write A=A(p) and B=A(p′). For each row in B ∖ A or A ∖ B, the change at the all-zero C setting is a direct local arc from j with that change direction. For every arc of H entering a row in A the local graph at **the same (p,0)** contains that negative arc. Each propagation step therefore appends one negative arc and reverses the direction of a change. By induction, membership in P or M gives a walk from j whose sign times the direction of the j flip yields the indicated direction. This remains true when both signs are reachable. The trace property proves this assertion for every actual change in k.

Consider a changed coordinate i of g. If readiness of i changes, the direction agrees with the readiness change, since the unready endpoint gives zero. The direct arc from j works. Otherwise i is ready at both ends. An increase requires some formerly active C inhibitor to turn off, and a decrease requires a new one to turn on. Append the corresponding inhibitory arc into i to the walk for the change in k. That last arc is active at (p,0) because i is ready. This covers direct and indirect effects, including a possible self-dependence of g.

Thus every arc in the local graph of g at p lifts with its sign to a walk in the local graph of f at (p,0), independently of which j was flipped. A negative cycle would lift to a negative closed walk there, which is impossible. The five-dimensional theorem supplies the desired contradiction. This proves the lemma. Choosing unrelated solutions of the eliminated equations at adjacent assignments would not justify the lifting step.

## 2. The conflict graph

Define the following relation on vertices, using the original negative arcs.

    x attacks y   iff   some member of L(x) inhibits some member of L(y).

The undirected conflict graph N joins x,y when either attacks the other. It has no loops by Section 1. If p < x then N(p) is contained in N(x), by inclusion of the ancestor sets. Every root of the positive order has at least two negative inputs and hence two neighbors. This proves minimum degree at least two throughout. Vertices with identical open neighborhoods can be freely permuted in N, so within each such class require the positive order to respect increasing indices.

For any maximal independent set S of N all ancestors of its vertices belong to S. Indeed any missing ancestor could be added by neighborhood inclusion. At the state with exactly S true, all those rows give one. A vertex x outside S is called enabled if its row also gives one. There must be at least one enabled vertex. All strict ancestors of an enabled x lie in S, and no member of S attacks x. In particular, for every y in S adjacent to x,

* x attacks y and y does not attack x,
* no strict ancestor of x is adjacent to y.

Use D to store ordered pairs (x,y) satisfying these two properties. We store only pairs forced by the current branch. Such a pair guarantees a direct negative arc from **x itself** to some member of L(y), since ancestors of x cannot supply the attack. Conversely, if x is outside S and D(x) contains all its neighbors in S, then x is enabled. No strict ancestor of x can have a neighbor in S, so maximality puts all such ancestors in S. No negative input to x belongs to S.

Each sink v needs a maximal independent set where it is the **unique** enabled outside vertex. To prove this, return to the clamped solution at v equal to zero. Its true set S is independent and contains all the strict ancestors of v. Every outside vertex except v has a neighbor in S. Indeed follow a false positive input backwards through zero rows until finding an inhibitor in S. This must terminate and cannot reach v since v is a sink. If v has no neighbor in S, just turn v on. No member of S can turn off and no other outside row can turn on, since v has only negative uses. This would give a fixed point. Hence S is maximal independent and only v is enabled. In particular each sink needs a different such set.

A further necessary condition used below is that for each v, **some neighbor of v is not attacked by v**. Otherwise set all of L(v) to one and all neighbors of v to zero. The former rows are satisfied, and for each attacked neighbor one may force the target of the inhibition to zero along with its positive descendants. All vertices on the positive path to the neighbor are themselves neighbors, so their rows give zero as required. This face is invariant. Equivalently one can set just the members of the chosen paths to zero together with L(v) set to one.

## 3. Odd cycles and forced orientations

For a directed cycle of odd length in D, replace every x → y by a negative arc from x to a member of L(y) and a positive path from there to y. This gives a negative closed walk. Its side literals must conflict somewhere, since otherwise the entire walk is present in one local graph. A positive side literal h occurs in a row of L(y), so h is a strict ancestor of y. Its negative occurrence inhibits some member of L(z) for another cycle vertex z, as there are no conflicts inside L(y). Thus

    h < y,  h adjacent to z,  z outside D(y) and outside the incoming D-neighbors of y.

The two exclusions follow from the properties of D. In particular directed triangles in D are impossible. The function `odd` rejects any odd cycle lacking such a possible pair. Its accumulated mask is the union of possible z over the vertices already on the path. Once this meets the path, that path need not be checked further for this test.

Call a conflict x,z **primitive** when no strict ancestor of either endpoint is adjacent to the other. It then has a direct negative arc in at least one direction. If x → y → z is in D and x,z form a primitive conflict, then x → z must be in D. Otherwise a negative arc from z to x exists. Close the two expanded steps through y with this arc. A positive side input from a strict ancestor of x cannot inhibit within L(y) by the first D pair, or within L(z) by primitivity. The corresponding exclusions at y are the first and second D pairs, and at z they are the second D pair and primitivity. Hence this negative walk would be local.

## 4. Exhaustive replay

The Python program uses only integers for the proof. It first generates every simple undirected graph up to relabeling, including disconnected ones. The graph generation code is adapted from my [candidate #2335](https://lefttosolve.com/biology/p/bd-reducers-of-fixation-exist) for unweighted graphs. Deleting a vertex with minimum degree and then least degree-neighborhood signature shows that `extensions` and the signature filter cannot lose an isomorphism class. If the deleted degree is k, the remaining minimum is at least k−1, and every remaining vertex of degree k−1 must be adjacent to the new vertex. Those are exactly the restrictions used for generation. Every encoding is the lower triangle after a permutation. Refinement and individualization only choose permutations, and equal complete codes are always isomorphic. As a separate size check Burnside's count uses all permutation cycle types. The number of edge orbits inside a cycle of length k is floor(k/2), and between two cycles of lengths k,l it is gcd(k,l). Each edge orbit may be included or excluded independently. Ten vertices need 45 edge bits. Neighbor-color counts have at most nine neighbors and use base 11 below the 36-bit shift. Even after doubling for an individualization the signatures fit unsigned 64 bits. Vertex sets fit unsigned 16 bits.

Before entering the scalar search, `viable` applies the minimum degree test and forms the union of all possible strict ancestor sets from neighborhood inclusion and the tie rule. This union must contain at least six senders by Section 1. The program repeats that test as it removes possibilities and again when choosing actual strict ancestors. In an incomplete assignment it counts the sources used so far together with every possible source from an unassigned set.

For each remaining N the program proceeds as follows.

1. `screen` forms possible ancestor sets by neighborhood inclusion and the tie rule. The search lists maximal independent sets with a pivot in the available or excluded vertices. Any completion must meet that pivot or its neighbors. For each possible choice it recurses with neighbors removed, excluding earlier choices to prevent duplication.
2. From empty D, repeatedly discard an ancestor possibility p < x if it conflicts with a D-successor of x or has a D-arc to a D-predecessor of x. Apply the primitive two-step rule when both possible ancestor lists certify primitivity. Repeat after new arcs. Opposite directions, directed triangles and the other odd-cycle obstructions are rejected. Vertices outside the union of possible ancestors are certainly sinks.
3. For each maximal set S consider all possible enabled vertices x. Reject a choice that would contradict a D-pair or force a triangle by taking every conflict from x into S. For a sink or a vertex with no possible ancestor, require room for two inputs. When enabled, positive inputs can only come from possible ancestors in S and negative inputs from neighbors outside both S and D(x). With no enabled requirement simply omit the S restrictions. Every D-pair forbids a reverse raw inhibition, and D(x) cannot contain every neighbor. When D already makes one or more outside vertices enabled, only a single forced vertex could possibly be uniquely enabled there. Check that every known sink still has an opportunity for its unique witness and force the choice if just one remains. Otherwise branch on every possible enabled vertex for an uncovered maximal set with fewest choices.
4. Once every maximal set is covered, `finish` enumerates the transitive positive orders allowed by the current ancestor masks. Inclusion and tie order already ensure acyclicity. On assigning each strict ancestor set, test transitive containment in both directions against the earlier ones. The program requires that for any stored x → y all neighbors of x strictly below y are in D(x) too. This holds for the way pairs were inserted. An enabled choice inserts all neighbors in an ancestor-closed set, and the two-step rule inserts only a primitive pair.
5. Each cover relation of the positive order must be a direct positive arc. Each stored x → y with no neighbor of x below y must be a direct negative arc. A sink must have a primitive conflict. Indeed take its unique witness S, select any of its neighbors there and descend to a minimal such neighbor. No strict ancestor of the sink is adjacent to that neighbor. The program also checks the condition on positive sources outside L(v) and rejects a vertex already known to attack every neighbor.
6. In `raw`, an uncovered primitive conflict branches on either direction. A vertex missing an outgoing inhibition branches on every possible destination. A root or sink with fewer than two possible inputs including all strict positive ancestors and the selected negative inputs must add another negative input, and we try every permitted one. Each branch selects a subset of mandatory arcs. If both directions or several inputs are present, the true network follows at least one branch. At every node `local` tries simple cycles of the mandatory arcs, starting with their least vertex. For each traversed arc it demands every possible other input to the target simultaneously, using all strict ancestors as positive and all neighbors except outgoing D-neighbors as negative. If even these extra side literals are consistent on a negative cycle, then the actual cycle is local. If these tests still leave a branch open, add each optional inhibition temporarily. An unavoidable local negative cycle using the enlarged mandatory set excludes the tested edge from any completion, so it can also be removed from the possible side inputs. After each pass recheck all mandatory cycles with these smaller sets of guards. Repeat until rejection or no further change. The previous guard sets are restored when returning to other branches. Any unresolved case raises an exception.

The upper-bound check from #168 evaluates every state of Ruet's network and each single-bit perturbation, reconstructing the signed local graph and looking for a negative closed walk by parity reachability. As a positive control the search must leave a branch open on that example's twelve-vertex conflict graph.

At order ten the graph generator returns 12,005,168 classes, with 239,365 entering the D search. There are 8,799,597 recursive calls, 3,815 completed covers, 38,452 positive order trials and 64,412 calls in the mandatory-arc search. None survives. An earlier local C++ replay without the six-sender lemma also excluded order ten, with more than 1.8 billion calls in its cover search.

Run `python3 -I run.py` in the project's Python 3.12 environment with assertions enabled. The interval uses exact string endpoints. The clock is used only for elapsed times.
