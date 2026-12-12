# The eleven-vertex gap for and-nets

The **sandboxed interval is [11,12]**. In a minimum eleven-vertex example, the number of vertices with a positive outgoing arc must be **six or seven**, after unary normalization. The bounded Python program proves this restriction, rules out all orders up to ten, and checks a twelve-vertex construction of [Ruet, Theorem A](https://arxiv.org/abs/1512.01573).

This strengthens [candidate #3051](https://github.com/woud420/left-to-solve-biology/tree/df086195615de0d9cfcdf5e7a8e2e715b04006be/evidence/and-net-no-local-negative-cycle-no-fixed-point-min-dimension/woud420-3) by extending the selection lemma to six eliminated vertices, and adding an exhaustive search at order eleven when at least eight vertices send positive arcs.

The external C++ supplement at the end reports a further exclusion of the remaining cases. It is not part of the certified Python interval.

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

### Extending the selector to six eliminated vertices

Take the same H on six vertices. If H has no directed odd cycle, decompose it into strongly connected components and solve in an order with all outside predecessors already solved. In each component choose a reference vertex and color each vertex by the parity of any directed path to it from that reference. The color is well-defined since a directed return path exists and all directed closed walks are even. Every internal arc crosses colors.

Within a component iterate the kernel equations synchronously, with the solved bits treated as constants. Start with zero on the first color and one on the second. Complementing the second color turns this into monotone iteration from the bottom, so the iterates stabilize in at most the order of the component many strict steps. Use the same colors and initialization at every ready set.

To check the trace property compare the iterations for A,B. A change in a row belonging to just one ready set has the corresponding initial sign. A row ready in both can increase only by a decrease of some inhibiting bit, or decrease only by an increase of some inhibiting bit. This is either a bit from a previously solved component or a bit from the previous iteration. The target belongs to A, so the rules defining P and M propagate this change. Induction over the component order and the iteration number proves the two trace inclusions.

Otherwise H contains a directed five-cycle, by the exclusion of loops and directed triangles. Label it cyclically from 0 to 4. On these vertices enumerate every subset of reverse rim arcs and every subset of the five chords from i to i+2, with indices modulo five. The opposite chord would close a directed triangle. Reject any directed triangle, and retain a lexicographically least representative under rotations. Add the sixth vertex in all ways, with arbitrary sets of incoming and outgoing neighbors except when the two sets and a rim-subgraph arc make a triangle. This covers all H in the remaining case. Extra copies with different marked cycles are harmless. As above the program constructs and directly checks a selector on each template. The totals are 8,625 templates and 32,485,941 ordered pairs.

In particular the six-sender conclusion applies also to a minimum counterexample of order eleven. If there were at most five senders, retain five coordinates including them all and apply this selection rule on the remaining six.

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

Before entering the scalar search through order ten, `viable` applies the minimum degree test and forms the union of all possible strict ancestor sets from neighborhood inclusion and the tie rule. This union must contain at least six senders by Section 1. The program repeats that test as it removes possibilities and again when choosing actual strict ancestors. In an incomplete assignment it counts the sources used so far together with every possible source from an unassigned set.

For each remaining N the program proceeds as follows.

1. `screen` forms possible ancestor sets by neighborhood inclusion and the tie rule. The search lists maximal independent sets with a pivot in the available or excluded vertices. Any completion must meet that pivot or its neighbors. For each possible choice it recurses with neighbors removed, excluding earlier choices to prevent duplication.
2. From empty D, repeatedly discard an ancestor possibility p < x if it conflicts with a D-successor of x or has a D-arc to a D-predecessor of x. Apply the primitive two-step rule when both possible ancestor lists certify primitivity. Repeat after new arcs. Opposite directions, directed triangles and the other odd-cycle obstructions are rejected. Vertices outside the union of possible ancestors are certainly sinks.
3. For each maximal set S consider all possible enabled vertices x. Reject a choice that would contradict a D-pair or force a triangle by taking every conflict from x into S. For a sink or a vertex with no possible ancestor, require room for two inputs. When enabled, positive inputs can only come from possible ancestors in S and negative inputs from neighbors outside both S and D(x). With no enabled requirement simply omit the S restrictions. Every D-pair forbids a reverse raw inhibition, and D(x) cannot contain every neighbor. When D already makes one or more outside vertices enabled, only a single forced vertex could possibly be uniquely enabled there. Check that every known sink still has an opportunity for its unique witness and force the choice if just one remains. Otherwise branch on every possible enabled vertex for an uncovered maximal set with fewest choices.
4. Once every maximal set is covered, `finish` enumerates the transitive positive orders allowed by the current ancestor masks. Inclusion and tie order already ensure acyclicity. On assigning each strict ancestor set, test transitive containment in both directions against the earlier ones. The program requires that for any stored x → y all neighbors of x strictly below y are in D(x) too. This holds for the way pairs were inserted. An enabled choice inserts all neighbors in an ancestor-closed set, and the two-step rule inserts only a primitive pair.
5. Each cover relation of the positive order must be a direct positive arc. Each stored x → y with no neighbor of x below y must be a direct negative arc. A sink must have a primitive conflict. Indeed take its unique witness S, select any of its neighbors there and descend to a minimal such neighbor. No strict ancestor of the sink is adjacent to that neighbor. The program also checks the condition on positive sources outside L(v) and rejects a vertex already known to attack every neighbor.
6. In `raw`, an uncovered primitive conflict branches on either direction. A vertex missing an outgoing inhibition branches on every possible destination. A root or sink with fewer than two possible inputs including all strict positive ancestors and the selected negative inputs must add another negative input, and we try every permitted one. Each branch selects a subset of mandatory arcs. If both directions or several inputs are present, the true network follows at least one branch. At every node `local` tries simple cycles of the mandatory arcs, starting with their least vertex. For each traversed arc it demands every possible other input to the target simultaneously, using all strict ancestors as positive and all neighbors except outgoing D-neighbors as negative. If even these extra side literals are consistent on a negative cycle, then the actual cycle is local. If these tests still leave a branch open, add each optional inhibition temporarily. An unavoidable local negative cycle using the enlarged mandatory set excludes the tested edge from any completion, so it can also be removed from the possible side inputs. After each pass recheck all mandatory cycles with these smaller sets of guards. Repeat until rejection or no further change. The previous guard sets are restored when returning to other branches. Any unresolved case raises an exception.

The upper-bound check from #168 evaluates every state of Ruet's network and each single-bit perturbation, reconstructing the signed local graph and looking for a negative closed walk by parity reachability. As a positive control the search must leave a branch open on that example's twelve-vertex conflict graph.

At order ten the graph generator returns 12,005,168 classes, with 239,365 entering the D search. There are 8,799,597 recursive calls, 3,815 completed covers, 38,452 positive order trials and 64,412 calls in the mandatory-arc search. None survives. An earlier local C++ replay without the six-sender lemma also excluded order ten, with more than 1.8 billion calls in its cover search.

## 5. The bounded eleven-vertex pass

For the upper restriction on the number of positive senders, use the same search with its sender threshold raised to eight **only at order eleven**. No assumptions about the numbers of positive arcs or their distribution among recipients are added.

Generate order eleven from the order-ten representatives. Retain every permissible extension by a vertex of minimum degree at least two, allowing ties for **largest** neighbor signature among the minimum-degree vertices. Here the signature is the sum over neighbors j of 16 raised to the degree of j. Each digit counts at most ten, the highest position is ten and the code fits in 44 bits. This final extension step can keep several copies of an isomorphism class.

Deleting such a minimum-degree vertex leaves minimum degree at least one. There is no possible smaller open neighborhood strictly contained in its neighborhood. Any possible incoming positive ancestry must come from vertices with the identical neighborhood. Within this class the choice of deleted vertex is free, since its members have identical signatures. Choose one minimal in the true positive order, so none of the other vertices has an outgoing positive arc to it. Deletion therefore loses at most one sender. The remaining positive ancestry respects neighborhood inclusion in the parent. New equalities of neighborhoods can be handled by reordering within the corresponding classes in the parent, since the order is acyclic. Thus the parent must allow at least seven senders. When we re-extend, the full set of positive possibilities is recomputed with the enlarged graph. Reordering a class of identical neighborhoods never changes the labeled adjacency matrix.

Exactly 32,763 parents pass the initial filter and 319,240 extensions enter the maximal-set search. It makes 6,031,993 calls and leaves no completed cover. Thus the two remaining sender counts in this bounded program are six and seven.

Run `python3 -I run.py` in the project's Python 3.12 environment with assertions enabled. The interval uses exact string endpoints. The clock is used only for elapsed times.

## Supplement. An external search for the two remaining cases

This section is an additional computation for human review. It does **not** raise the claimed lower endpoint in `claim.json`. The sandbox runs only the Python above. The complete order-eleven search requires a separate C++20 replay beyond its time limit.

The initial local run left **no surviving branch** after 4,430,593,800 calls to the cover search, 2,070,780 completed covers and 96,675,891 calls to the raw search. It took 1,643 seconds after generation of the parent graphs. Together with the positive control and the selector check, this is computational evidence for **d_∧ = 12**. The conclusion uses the pruning arguments above and the general Boolean result through dimension five. Please review these and reproduce the longer pass separately.

### Input and coverage

Use the same generator to produce the order-ten lower triangles. The full order-eleven search uses Section 5 with eight replaced by six, and seven by five for the parent filter. Strict containment of neighborhoods is still impossible into the deleted vertex. There are 1,453,051 surviving parents. Eliminate disconnected extensions. Every negative arc lies in the conflict graph and every positive arc has endpoints with a common neighbor, by the minimum degree and inclusion of neighborhoods. Separate components would therefore give separate smaller networks, each having a fixed point, a contradiction.

This gives 33,252,294 extensions counting repeats. The histogram by number of possible senders at the start is

| Possible senders | Extensions |
| --- | --- |
| 6 | 27,852,987 |
| 7 | 5,080,067 |
| 8 | 317,183 |
| 9 | 2,057 |
| 10 or 11 | 0 |

### Search details

The C++ search uses the same mathematical tests. A row in `poss` gives possible positive ancestors, `parents` the actual strict ancestor set, and `polar` the mandatory positive arcs pointing outwards. A row of `O` lists mandatory outgoing inhibitions and a row of `ban` excludes incoming inhibitions. There are a few implementation differences.

* After a D cover the program enumerates transitive positive orders and checks the sender count at completion. For each v it requires some positive ancestor outside L(v) of a vertex outside L(v), necessary by Section 1. It computes all primitive conflicts in the chosen order and requires one for each sink.
* Inside the raw search, use the maximal sets again. An outside vertex with a missing ancestor or an already mandatory incoming inhibition from the set cannot be enabled. One with all ancestors present and no permitted inhibitor in the set is forced. A root or sink always needs room for two inputs. `used` records possible unique witnesses and `single` vertices with multiple opportunities. When the code branches on an enabled x at S, every incoming inhibition from S to x becomes forbidden. A primitive conflict with a member of S must now be directed from x to that member. Whenever a branch adds such requirements there was a previously possible inhibition from S, so the recursion makes progress.
* Each value in `sems` is L(v) for one v. The array `bad` records the union of already mandatory inhibitors of each row and its ancestors. Remove from the neighbors of v all vertices which these arcs already show to be attacked by v. If none remain, the invariant-face argument of Section 2 applies. Skipping this check when there is just one available choice cannot lose a solution.
* `raw_completions` counts nodes at which every maximal independent set already has a forced enabled vertex. Further mandatory inhibition and cycle tests follow. Any surviving branch prints its parent code and extension, followed by the conflict, ancestor and mandatory outgoing inhibition masks, then exits with code 2. A separate positive control requires the search to keep a branch at Ruet's example.

The masks have at most twelve bits and the independent-set buffer can accommodate every subset. The lower triangles are unsigned 64-bit words in host byte order. The parent generator is independently count-checked by Burnside. As a cross-check the SHA-256 of this run's little-endian order-ten input is `2067d1d9ae4832631347c713ddcee435e1256392cb02b0d47b4a1a6ca6e850ef`.

### Reproduction outside the sandbox

Save the C++ block as `replay.cpp` and the Python block as `parents.py` in the same folder as the candidate's `run.py`. With Python 3.12 and NumPy 2.2.6, run

```sh
python3 -I run.py
c++ -O3 -std=c++20 replay.cpp -o replay
./replay control
python3 -I parents.py
./replay < parents.bin
```

```python
from pathlib import Path
from runpy import run_path
import hashlib

proof = run_path("run.py")
np = proof["np"]
graphs = np.zeros((1, 1), np.uint16)
components = {}
for n in range(1, 11):
    total, components[n] = proof["class_counts"](n, components)
    if n > 1:
        labels = proof["canonical"](graphs)
        if len(labels) != total:
            raise ArithmeticError("wrong number of parent graphs")
        if n < 10:
            graphs = proof["unpack"](n, labels)
print(len(labels), hashlib.sha256(labels.astype("<u8").tobytes()).hexdigest())
Path("parents.bin").write_bytes(labels.astype("=u8").tobytes())
```

```cpp
#include <algorithm>
#include <array>
#include <bit>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <iostream>
#include <string>
#include <vector>
using namespace std;
#define FOR(i, M)                                                              \
  for (unsigned i##_ = M, i = 0; i##_ && (i = std::countr_zero(i##_), true);   \
       i##_ &= i##_ - 1)
using G = array<unsigned, 12>;
using L = unsigned long long;
static inline unsigned B(int i) { return 1u << i; }
static int n;
static unsigned V;
static G N, poss;
static unsigned fixeds[4096], nf;
static long long nodes, term;

void mis(unsigned R, unsigned P, unsigned X) {
  if (!P) {
    if (!X)
      fixeds[nf++] = R;
    return;
  }
  int u = std::countr_zero(P | X);
  FOR(i, P & (N[u] | B(u))) {
    mis(R | B(i), P & ~(N[i] | B(i)), X & ~(N[i] | B(i)));
    P -= B(i);
    X |= B(i);
  }
}
// Bit sets describe rows. N is undirected, D and O point outwards, guard and
// parents list possible inputs.
G cuts, allowed, gain;
static unsigned nsems;
static unsigned sems[4096];
static G cover, prim, parents, desc, polar;
static long long orders, branches, complete;

static G win, wp;
static unsigned sinks;

bool cycle(unsigned first, unsigned v, unsigned used, unsigned pos,
           unsigned neg, bool sign, const G &O, const G &guard) {
  FOR(w, (O[v] | polar[v]) & ~((used & ~B(first)) | (B(first) - 1))) {
    unsigned p = pos | (parents[w] & ~B(v)), q = neg | (guard[w] & ~B(v));
    if (p & q)
      continue;
    bool bit = sign ^ bool(O[v] & B(w));
    if (w == first) {
      if (bit)
        return true;
    } else if (cycle(first, w, used | B(w), p, q, bit, O, guard))
      return true;
  }
  return false;
}
bool raw(G O, G ban) {
  branches++;
  G I = {}, guard = {};
  FOR(i, V) FOR(j, O[i]) I[j] |= B(i);
  FOR(i, V) {
    guard[i] = N[i] & ~ban[i];
    if (I[i] & ban[i])
      return false;
    if (!parents[i] && popcount(guard[i]) < 2)
      return false;
    if (!desc[i] && popcount(parents[i] | guard[i]) < 2)
      return false;
  }

  G bad = {};
  FOR(i, V) {
    unsigned can = 0;
    FOR(j, N[i]) if (guard[j] & B(i)) can |= B(j);
    if (!can)
      return false;
    bad[i] = I[i];
    FOR(j, parents[i]) bad[i] |= I[j];
  }
  unsigned best = 100, sel = 0, cand = 0;
  unsigned used = 0, single = 0;
  unsigned unique[12] = {};
  for (unsigned j = 0; j < nf; j++) {
    unsigned s = fixeds[j];
    unsigned f = 0, forced = 0;
    FOR(x, V & ~s) {
      if ((parents[x] & ~s) || (I[x] & s))
        continue;
      if ((!parents[x] || !desc[x]) &&
          popcount((guard[x] & ~s) | parents[x]) < 2)
        continue;
      if (!(guard[x] & s))
        forced |= B(x);
      f |= B(x);
    }
    unsigned opts = forced ? ((forced & (forced - 1)) ? 0 : forced) : f;
    FOR(x, opts & sinks) unique[x] = s;
    single |= used & opts;
    used |= opts;
    if (forced)
      continue;
    if (!f)
      return false;
    unsigned k = popcount(f);
    if (k < best) {
      best = k;
      sel = s;
      cand = f;
    }
  }
  if (sinks & ~used)
    return false;
  FOR(i, sinks & ~single) {
    unsigned s = unique[i];
    if (guard[i] & s) {
      best = 1;
      sel = s;
      cand = B(i);
      break;
    }
  }
  FOR(i, V) if (cycle(i, i, B(i), 0, 0, false, O, guard)) return false;
  if (best != 1) {
    for (unsigned j = 0; j < nsems; j++) {
      unsigned s = sems[j], v = 0;
      FOR(x, s) v |= N[x];
      unsigned keep = v;
      FOR(x, v) if (bad[x] & s) keep ^= B(x);
      if (!keep)
        return false;
    }
  }
  if (best != 100) {
    FOR(x, cand) {
      auto o = O, b = ban;
      b[x] |= sel;
      o[x] |= sel & prim[x];
      if (raw(o, b))
        return true;
    }
    return false;
  }
  complete++;
  FOR(i, V) {
    unsigned missing = prim[i] & ~(O[i] | I[i]);
    if (missing) {
      unsigned j = countr_zero(missing);
      auto o = O;
      o[i] |= B(j);
      if (raw(o, ban))
        return true;
      O[j] |= B(i);
      return raw(O, ban);
    }
  }
  FOR(x, V) {
    unsigned outgoing = 0;
    FOR(y, N[x]) if (guard[y] & B(x)) outgoing |= B(y);
    if (!O[x]) {
      FOR(y, outgoing) {
        auto o = O;
        o[x] |= B(y);
        if (raw(o, ban))
          return true;
      }
      return false;
    }
    if ((!parents[x] || !desc[x]) && popcount(I[x] | parents[x]) < 2) {
      FOR(y, guard[x] & ~I[x]) {
        auto o = O;
        o[y] |= B(x);
        if (raw(o, ban))
          return true;
      }
      return false;
    }
  }
  // Ban edges which close an unconditionally active negative cycle.
  bool changed;
  do {
    changed = false;
    FOR(i, V) FOR(j, guard[i] & ~I[i]) {
      O[j] |= B(i);
      FOR(x, V) if (cycle(x, x, B(x), 0, 0, false, O, guard)) {
        guard[i] ^= B(j);
        changed = true;
        break;
      }
      O[j] ^= B(i);
    }
    if (changed)
      FOR(x, V) if (cycle(x, x, B(x), 0, 0, false, O, guard)) return false;
  } while (changed);
  win = O;
  wp = parents;
  return true;
}
bool calculate() {
  orders++;
  cover = parents;
  prim = N;
  polar.fill(0);
  desc.fill(0);
  FOR(i, V) {
    FOR(j, parents[i]) {
      cover[i] &= ~parents[j];
      desc[j] |= B(i);
      prim[i] &= ~N[j];
    }
    FOR(j, cover[i]) polar[j] |= B(i);
  }
  unsigned positive = 0;
  FOR(i, V) {
    FOR(j, prim[i]) if (!(prim[j] & B(i))) prim[i] ^= B(j);
    if (!prim[i] && !desc[i])
      return false;
    if (parents[i])
      positive |= B(i);
  }
  if (!positive)
    return false;
  if (popcount(positive) < 2)
    return false;
  unsigned nc = 0;
  FOR(x, V) if (desc[x]) nc++;
  if (nc < 6)
    return false;
  FOR(x, V) {
    unsigned remainder = positive & ~(parents[x] | B(x)), blockers = 0;
    FOR(y, remainder) blockers |= parents[y];
    if (!(blockers & ~(parents[x] | B(x))))
      return false;
  }

  sinks = 0;
  FOR(i, V) if (!desc[i]) sinks |= B(i);
  if (unsigned(popcount(sinks)) > nf)
    return false;
  nsems = 0;
  FOR(x, V) sems[nsems++] = parents[x] | B(x);

  return raw(gain, cuts);
}
// A negative walk requires both signs of some side literal.
bool detect(unsigned start, unsigned i, unsigned used, unsigned available,
            const G &D, const G &extra) {
  FOR(j, D[i] & ~((B(start) - 1) | (used & ~B(start)))) {
    if (j == start) {
      if ((popcount(used) & 1) && !(available & used))
        return true;
    } else if (detect(start, j, used | B(j), available | extra[j], D, extra))
      return true;
  }
  return false;
}
bool propagate(G &D, G &anc) {

  for (;;) {
    G I = {};
    FOR(x, V) FOR(y, D[x]) I[y] |= B(x);
    unsigned senders = 0, receivers = 0;
    G hidden = {};
    FOR(x, V) {
      if (D[x] & I[x] || D[x] == N[x])
        return false;
      auto Z = poss[x];
      FOR(p, poss[x]) if (N[p] & D[x] || D[p] & I[x]) Z -= B(p);
      anc[x] = Z;
      FOR(p, Z) hidden[x] |= N[p];
      hidden[x] &= ~(I[x] | D[x]);
      senders |= Z;
      if (Z)
        receivers |= B(x);
    }
    if (popcount(senders) < 6 || popcount(receivers) < 2)
      return false;
    FOR(x, V) if (!(senders & B(x)) || !anc[x]) {
      if (popcount(anc[x] | (N[x] & ~D[x])) < 2)
        return false;
    }
    bool changed = false;
    FOR(x, V) FOR(y, D[x]) {
      if (D[y] & I[x])
        return false;
      FOR(z, D[y] & N[x] & ~D[x]) {
        if (!(anc[x] & N[z]) && !(anc[z] & N[x])) {
          D[x] |= B(z);
          changed = true;
        }
      }
    }
    if (changed)
      continue;
    FOR(x, V)
    if (I[x] && D[x] && detect(x, x, B(x), hidden[x], D, hidden))
      return false;
    return true;
  }
}
// Assign one ancestor set at a time and check transitivity with the earlier
// sets.
bool realize(unsigned v, const G &D) {
  if (v == unsigned(n)) {
    G need = {};
    FOR(x, V) {
      FOR(y, D[x]) {
        if ((N[x] & parents[y]) & ~D[x])
          return false;
        if (!(N[x] & parents[y]))
          need[x] |= B(y);
      }
    }
    cuts = D;
    gain = need;
    return calculate();
  }
  auto A = allowed[v];
  for (unsigned w = A;; w = (w - 1) & A) {
    bool ok = true;
    FOR(x, w) {
      if (x < v && (parents[x] & ~w)) {
        ok = false;
        break;
      }
    }
    FOR(x, B(v) - 1) if ((parents[x] & B(v)) && (w & ~parents[x])) {
      ok = false;
      break;
    }
    if (ok) {
      parents[v] = w;
      if (realize(v + 1, D))
        return true;
    }
    if (!w)
      break;
  }
  return false;
}
// Cover the maximal independent sets by forced challengers.
bool dfs(G D) {
  nodes++;
  G anc;
  if (!propagate(D, anc))
    return false;
  unsigned best = 100, sel = 0, cand = 0;
  unsigned maxs = V;
  G I = {};
  FOR(x, V) {
    maxs &= ~anc[x];
    FOR(y, D[x]) I[y] |= B(x);
  }
  if (popcount(maxs) > n - 6 || unsigned(popcount(maxs)) > nf)
    return false;
  // Exclude choices closing a two-cycle or triangle.
  G forbid = I;
  FOR(x, V) FOR(y, I[x]) forbid[x] |= I[y];
  unsigned used = 0, once = 0;
  G where = {};
  for (unsigned j = 0; j < nf; j++) {
    unsigned s = fixeds[j];
    unsigned choices = 0, forced = 0;
    FOR(x, V & ~s) {
      if (forbid[x] & s)
        continue;
      if (((maxs & B(x)) || !anc[x]) &&
          popcount((s & anc[x]) | (N[x] & ~(D[x] | s))) < 2)
        continue;
      if (!(s & N[x] & ~D[x]))
        forced |= B(x);
      choices |= B(x);
    }
    auto opt = forced ? (popcount(forced) == 1 ? forced : 0) : choices;
    once |= used & opt;
    used |= opt;
    FOR(i, opt & maxs) where[i] = s;
    if (forced)
      continue;
    if (!choices)
      return false;
    unsigned k = popcount(choices);
    if (k < best) {
      best = k;
      sel = s;
      cand = choices;
    }
  }
  if (maxs & ~used)
    return false;
  FOR(i, maxs & ~once) if (where[i] & N[i] & ~D[i]) {
    best = 1;
    sel = where[i];
    cand = B(i);
    break;
  }
  if (best == 100) {
    term++;
    allowed = anc;
    return realize(0, D);
  }
  FOR(x, cand) {
    auto T = D;
    T[x] |= sel & N[x];
    if (dfs(T))
      return true;
  }
  return false;
}

#include <cassert>
#include <chrono>
#include <cstring>
long long parents_seen, good_parents, checked, eligible, kept;
long long histogram[12];

vector<unsigned> by_size[12];

auto tstart = chrono::steady_clock::now();
void progress() {
  double dt =
      chrono::duration<double>(chrono::steady_clock::now() - tstart).count();
  cerr << "time " << dt << " seen " << parents_seen << " goodp " << good_parents
       << " checked " << checked << " viable " << eligible << " cases " << kept
       << " nodes " << nodes << " covers " << term << " orders " << orders
       << " raw " << branches << " raw_completions " << complete << '\n';
}
unsigned sources(int m, const G &g) {
  unsigned src = 0;
  for (int i = 0; i < m; i++) {
    poss[i] = 0;
    FOR(j, (B(m) - 1) & ~(B(i) | g[i])) {
      if (!(g[j] & ~g[i]) && (j < unsigned(i) || g[j] != g[i]))
        poss[i] |= B(j);
    }
    src |= poss[i];
  }
  return popcount(src);
}
void extensions(L label) {
  G par = {};
  unsigned dd = 10;
  L code = label;
  for (int i = 9; i >= 0; i--)
    for (int j = i - 1; j >= 0; j--) {
      if (code & 1) {
        par[i] |= B(j);
        par[j] |= B(i);
      }
      code >>= 1;
    }
  G deg = {};
  for (int i = 0; i < 10; i++) {
    deg[i] = popcount(par[i]);
    dd = min(dd, deg[i]);
  }
  if (dd < 1 || sources(10, par) < 5)
    return;
  good_parents++;
  unsigned req = 0;
  for (int i = 0; i < 10; i++)
    if (deg[i] == dd)
      req |= B(i);
  for (unsigned k = 2; k <= dd + 1; k++)
    for (unsigned sub : by_size[k]) {
      if (k > dd && (req & ~sub))
        continue;
      checked++;
      G d = deg;
      N = par;
      N[10] = sub;
      d[10] = k;
      FOR(i, sub) {
        N[i] |= B(10);
        d[i]++;
      }
      unsigned s = sources(11, N);
      if (s < 6)
        continue;
      eligible++;
      // Delete a minimum-degree point with maximal degree-neighbor code.
      auto sig = [&](int i) {
        L v = 0;
        FOR(j, N[i]) v += 1ULL << (4 * d[j]);
        return v;
      };
      L key = sig(10);
      bool canonical = true;
      for (int i = 0; i < 10; i++)
        if (d[i] == k && sig(i) > key) {
          canonical = false;
          break;
        }
      if (!canonical)
        continue;
      unsigned reach = 1;
      for (;;) {
        unsigned q = reach;
        FOR(x, reach) q |= N[x];
        if (q == reach)
          break;
        reach = q;
      }
      if (reach != V)
        continue;
      kept++;
      histogram[s]++;

      nf = 0;
      mis(0, V, 0);
      G D = {};
      if (dfs(D)) {
        cout << "survivor " << label << " " << sub << '\n';
        FOR(i, V) cout << N[i] << " " << wp[i] << " " << win[i] << '\n';
        cout.flush();

        exit(2);
      }
    }
}

int main(int argc, char **argv) {
  static_assert(sizeof(L) == 8);
  if (argc == 2 && string(argv[1]) == "control") {
    n = 12;
    V = B(n) - 1;
    N = {3140, 2440, 785, 1570, 3140, 2440, 785, 1570, 3686, 3532, 2969, 1843};
    if (sources(n, N) < 6)
      return 2;
    nf = 0;
    mis(0, V, 0);
    if (!dfs(G{}))
      return 2;
    cout << "Twelve-vertex control survives.\n";
    return 0;
  }
  if (argc != 1)
    return 3;
  n = 11;
  V = B(n) - 1;
  for (unsigned i = 0; i < B(10); i++)
    by_size[popcount(i)].push_back(i);
  L label;
  while (fread(&label, 8, 1, stdin) == 1) {
    if (label >> 45)
      return 4;
    parents_seen++;
    extensions(label);
    if (parents_seen % 1000000 == 0)
      progress();
  }
  if (ferror(stdin) || parents_seen != 12005168)
    return 3;
  progress();
  for (int i = 0; i < 12; i++)
    cerr << "send " << i << " " << histogram[i] << "\n";
  if (kept != 33252294)
    return 5;
  cout << "No surviving order-eleven branch.\n";
}

```
