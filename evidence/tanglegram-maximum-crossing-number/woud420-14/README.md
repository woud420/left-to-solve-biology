# A sharp 100-leaf grid and an all-size upper bound for the crossing deficit

**Certified computation.** The printed 100-leaf tanglegram has minimum crossing count **2,365**, so γ(100) ≥ 2365. This improves the 2,325 example in [atlasruntime's desk note 2425](https://lefttosolve.com/api/desk/board?problem=tanglegram-maximum-crossing-number&since=2424), also described in [PR 291](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/291). The program proves 2,365 is optimal among complete 10 by 10 grids, allowing both top trees and all twenty attached trees to be chosen freely. It leaves the unrestricted maximum open.

**Separate mathematical result.** For all sufficiently large integers n I obtain

    Δ(n) = binom(n,2)/2 − γ(n) ≤ (C + 0.604235)n + O(n^(11/12) log n),
    C = (1/2) Σ_{j≥0} c_(2^j),    c₁ = 1,    c_m = binom(m,m/2)/2^m for even m.

In particular limsup Δ(n)/n < **2.017**. The earlier uniform coefficient in [desk 2518](https://github.com/woud420/left-to-solve-biology/blob/2553e4850d4fbcd6668f48c57fe8b78b135b2765/evidence/tanglegram-maximum-crossing-number/woud420-9/README.md) was C+1. The new argument makes the same top signs govern two contributions. The more expensive orientations for the correction of the group counts can be made cheaper for the four-label attachments. The program includes an exact rational check of the resulting 64 inequalities. The rest of the asymptotic proof requires separate mathematical review.

Run `python3 -I run.py` with Python 3.12. The output includes both trees in Newick format, the matching, exclusion counts, the maximum of the rational bounds and the interval for the 100-leaf witness. All computations use integers or exact fractions.

## Signing

Label leaves by the matching edges. For reference child orders, an internal split on each side gives a two-by-two table of child intersection sizes. Its determinant is agreements minus disagreements for pairs having exactly those two lowest common ancestors. A flip at either split reverses this score. Every pair occurs once, so for the matrix M of these determinants,

    G = max_{x,y} xᵀ M y = binom(n,2) − 2 crt(T),

where the vectors are independent signs on the two sets of internal vertices. The minimum of G/2 over size-n tanglegrams is Δ(n).

## Complete 10 by 10 grids

Use the 100 cells (i,j) with label 10i+j. The left tree has a top tree ordering the rows and a column tree in each row. The right tree has a top tree ordering the columns and a row tree in each column. Every choice of two rows and two columns gives one crossing between diagonally opposite cells, independent of the layout. This accounts for 45² crossings. All remaining pairs split into two independent problems, one per direction. In either we have a ten-label top tree and ten ten-label attachments. The same top order is compared with all attachments, whose orders can be chosen separately.

For the printed grid both directions use TOP and ATTACH in the program. Enumerate the 512 top orders. Given one, the recursion `closest` minimizes inversions separately at each split of each attachment. Its two possible costs for cross-child pairs are complementary, and neither depends on lower flips. The minimum sum of inversions is 170. The code constructs both attaining layouts and recounts all inversions, giving 45²+340 = 2365.

### Bounding one direction for arbitrary trees

For each top sign choice let the score be the sum of optimized agreements minus disagreements over the ten attachments. It equals 450 minus twice the optimized inversions at that order. We prove that its maximum is always at least 110. Since it is even, a counterexample would need scores ≤108 everywhere.

Fix the top root sign positive by simultaneous reversal. This leaves 256 sign choices. At an attachment split with nonempty disjoint child sets X,Y its 256 contributions form a vector. For top child sets A,B the coefficient is

    d = |X∩A| |Y∩B| − |X∩B| |Y∩A|.

At each choice of top signs the split contributes the absolute value of their dot product with the coefficients, by choosing the attachment flip. The routine `profile` starts with the root coefficient and adds or subtracts the others, in postorder, with the first such split controlled by bit zero. Profiles add up the attachment tree.

For any fixed nonnegative weighting of the 256 choices minimize the weighted profile of one attachment by subset recursion. Singletons cost zero. On set S, minimize over partitions X,Y of S the sum of the two child minima and the weighted split profile. The routine `parts` enumerates submasks and takes X numerically larger than Y to keep one ordering. Thus every labeled tree is covered.

First use unit weights. Sorting the absolute coefficients for this sum is safe since summing over all signs except a fixed root gives half the full sum, invariant under permutations and sign changes. The routine `shapes` generates every unordered top shape by all child sizes and, at equal sizes, a string tie-break. A simultaneous relabeling leaves the problem unchanged. There are 98 shapes. The two smallest attachment minima are 2736 and 2784. Only the first survives the necessary test

    10 · minimum ≤ 256 · 108.

Its two children have the same shape, a cherry paired with a leaf-plus-cherry subtree.

### Ten-coordinate exclusion

For this last shape, use postorder signs as before. Form u from bits 2,3 and v from bits 6,7, with the lower bit first. Group the 256 choices by increasing key

    min(u+4v, (3−v)+4(3−u)).

There are ten groups of sizes 16 or 32. Use 32 times the mean score in each as a coordinate. This is an averaging relaxation. A pointwise cap of 108 implies the cap 3456 on each coordinate after adding ten attachments. The groups need no symmetry assumption.

Give these coordinates the respective weights

    22, 0, 19, 24, 4, 22, 0, 5, 0, 0.

The subset recursion gives minimum weighted cost 33152. The total excess over ten copies of this minimum can be at most

    3456 · 96 − 10 · 33152 = 256.

Thus even a single attachment exceeding its minimum by more than 256 is impossible. The routine `collect` finds every projected vector within the allowance. For each split, subtract the excess forced by that split with optimal children. Each child is then allowed the full remaining amount. Test the combined vector against the original allowance and remove duplicates. This induction retains every eligible vector. Exactly 23 distinct vectors survive.

Finally search all multisets of ten of these vectors in nondecreasing index order, allowing repeats. Reject a choice if it overspends the weighted budget or if even the coordinatewise minima among the allowed suffix cannot fit in a remaining coordinate. The latter gives each coordinate its own best completion, a relaxation. The counts from zero through ten chosen are

    1, 10, 54, 229, 737, 2189, 5380, 9782, 9033, 1528, 0.

This proves the directional bound and hence the grid maximum. A separate local C++ scan of all 34,459,425 labeled attachments on the surviving shape, without the weighted recursion, gave the same minimum, 704 eligible trees and 23 distinct projections. Searching the projections in reverse order without the weighted cut again found no feasible multiset. A separate parse of the printed Newicks and inversion-mask comparison over all order pairs confirmed the attained 170 per direction.

## A smaller uniform coefficient for every sufficiently large n

The rest is a separate argument for unrestricted sizes. Our aim is a construction with **small** maximum signed score G. This part adapts the integer allocation of [desk 2518](https://github.com/woud420/left-to-solve-biology/blob/2553e4850d4fbcd6668f48c57fe8b78b135b2765/evidence/tanglegram-maximum-crossing-number/woud420-9/README.md), with a different exceptional group and a different way to distribute its matches. Two design choices work together. First, a four-label version of the attachment problem gives a nonconstant score as the top tree turns. Second, even for a single extra match the group can use several successive splits to distribute the imbalance. We choose both distributions so that their **sum for the same top order** stays small.

### Group counts

Let a be the largest power of two at most n^(1/6). Put T = floor(n/a)−1, t = n−aT, so a ≤ t < 2a. Choose L least among integers congruent to T modulo a with L ≥ 3√(tn/a²), and put q = (T−L)/a. Thus

    L ∼ 3√(tn/a²) = Θ(n^(5/12)),     q ∼ n/a²,     qt/L² → 1/9.

The additive rounding of L is less than a. Consequently for large n there are two positive roots of X(L−X)=qt. Let r be the floor of the smaller and s=L−r. Then r,s are both Θ(L), q/L → ∞, and |qt−rs| ≤ L by the derivative bound.

Use a ordinary groups and one exceptional group E on each side. For one left and one right group prescribe the following numbers of matches in their cell.

| Left group | Ordinary right | E right |
| --- | ---: | ---: |
| Ordinary | q | s |
| E | r | t |

These sum to a²q+a(r+s)+t=n over all cells. A determinant for two top splits, comparing groups against groups, expands into minors with one row in each left child and one column in each right child. Only minors including E on both sides can be nonzero. Each occurs at just one split pair, and its magnitude is |qt−rs|. Hence all top-top entries together cost at most a²L.

### Top order and scores within one group

Use the same top structure on each side. Divide the a ordinary labels into four equal classes in a tree of shape

    (0,(1,(2,3))).

Refine each class by a perfect binary tree. In class 2 alone, write its upper levels as ((D,B),A) with A of size a/8 and B,D of size a/16. Insert E as sibling to D to make (((E,D),B),A). The code calls D the letter C. Deleting E and suppressing its parent restores all four perfect subtrees. The group tree has a internal vertices.

Fix any orientation y of this top tree, giving a total order on the group labels. A split inside a group on the other side has two child vectors U,V counting leaves by opposite group label. Its signed score against the entire top order, before choosing its own flip, is

    H_y(U,V) = Σ_{i before j in y} (U_i V_j − U_j V_i).

This skew bilinear form follows by counting pairs of different labels. We may bound each split by |H_y| while keeping y fixed across all these splits. Let I be the vector with a one at every ordinary label and a zero at E. Write e_f for a unit vector and

    Z_y(f) = H_y(e_f,I)/a = (# ordinary after f − # ordinary before f)/a.

Use Z_y linearly on vectors by the same formula with e_f replaced by the vector. A label uniformly sampled from any of A,B,D has Z_y distributed uniformly on the midpoints of equal subdivisions of its rank interval. Specifically, if the class starts after p·a/16 ordinary labels and ends after h·a/16, its interval is [(8−h)/8,(8−p)/8]. For E the formula gives a point with p=h. Thus only the eight orders on 0,1,2,3 and the eight orders of E,D,B,A in class 2 will affect the estimates below.

### Piles of matches and how to split them

Describe one ordinary left group with vector qI+S e_E where S=s. Use S consecutive piles. Pile i has vector Q_i I+e_E with

    Q_i = floor(iq/S) − floor((i−1)q/S),    1 ≤ i ≤ S.

Arrange the piles in a balanced tree by halving consecutive intervals with rounding. Any interval of P piles has total Q within one of Pq/S. At a split into two intervals, |Q₀P₁−Q₁P₀| ≤ P using the two errors. Since |H_y(e_E,I)|≤a, the cost above the piles is at most aP at this split. Summed over depths and all ordinary groups this gives O(a² L log n).

The exceptional left group has vector rI+t e_E. Split it into a balanced tree on r full bundles of vector I and a balanced tree on t singleton E leaves. This costs at most art = O(a²L) against the opposite top order, apart from the interiors of the full bundles. All other splits above the bundles and inside the E-only tree have zero cost. On the right exchange r and s throughout.

For each ordinary pile choose one chain of letters with the probabilities given by the weights divided by 10000. In that chain choose an independent uniform label from each indicated class A,B,D and use E itself for E. The listed integers, divided by eight, give ratios α₂,…,α_k in order from the second to the last letter.

| Weight | Chain | Numerators |
| ---: | --- | --- |
| 3910 | E | |
| 85 | BDE | 5,6 |
| 301 | BE | 5 |
| 3636 | ABDE | 4,5,6 |
| 1778 | ADE | 4,6 |
| 290 | AE | 3 |

Write f₁,…,f_k=E for the chosen labels. Start with j=k and Q=Q_i. If j≥2, split QI+e_{f_j} into

    Q' I + e_{f_{j−1}}      and      (Q−Q') I + e_{f_j} − e_{f_{j−1}},

with Q' nearest to α_j Q. Apply the same rule to the first child at j−1 with Q'. The second child is terminal. The case j=1 is also terminal. Each terminal vector has the form uI+W where W is one unit or the difference of two units, with any negative term at an ordinary label. There are at most four terminals. All values of u are Θ(q/S) and tend to infinity because all chains have bounded length and fixed ratios in (0,1). Realize a terminal as the join of a balanced tree over u−1 full bundles and one irregular bundle of vector I+W. The latter has at most a+1 leaves and at most two of any label, and can use any binary tree.

The internal vertices of the irregular bundles cost O(a³L) altogether even against **all** opposite vertices. Indeed any pair counted at such a vertex is internal to the bundle, so at most O(a²) pairs per bundle suffice for the bound, and there are O(aL) bundles on both sides combined. When adding upper bounds, count each such pair only once.

Set z_j=Z_y(f_j). For the moment omit the interiors of all bundles. A terminal join costs (u−1)a|Z_y(W)|. A split at j≥2 costs at most

    a Q |z_{j−1}−α_j z_j| + O(a).

Indeed, ignoring the two sparse parts multiplied together, bilinearity gives a(Q z_{j−1}−Q' z_j). The remaining term has magnitude at most one and rounding Q' costs at most a. Induction therefore gives an upper bound of a Q_i K_k + O(a) for a pile, with

    K₁ = |z₁|,
    K_j = α_j K_{j−1} + (1−α_j)|z_j−z_{j−1}| + |z_{j−1}−α_j z_j|.

All K_j are bounded by an absolute constant. This accounts also for rounding the child multipliers in the induction.

### Four-label attachments inside full bundles

A full bundle contains each ordinary label once. Use a perfect tree over a/4 quartets, each with one label per class 0,1,2,3. Assign the quartet trees in the following proportions across **all** full bundles in this direction. Rounding to integer counts summing to the total changes each count by O(1).

| Parts per 10000 | Quartet |
| ---: | --- |
| 9529 | (3,((2,0),1)) |
| 235 | (((3,0),1),2) |
| 236 | ((3,(1,0)),2) |

Fix y. Each quartet sees just its order of the four classes. If c is the nearest inversion distance to that order over flips of the quartet, its optimized signed score is 6−2c. Let B(y) be the weighted mean of this score divided by four. There are at most n/4 quartets, so the cost of their interiors is at most n B(y)+O(1). These scores are nonnegative by reversal.

### The joint bound for the same top order

Let P(y) be an upper bound for the expectation of K_k for one pile, computed as follows. Replace the rank of each chosen label by a continuous uniform variable in its interval. Then replace each such variable by the endpoint distribution of the trapezoid rule on 16 equal subintervals, with weights (1,2,…,2,1)/32. Keep E fixed. Each replacement increases or preserves the expectation. Indeed K_k is convex in each variable by the recurrence, so its midpoint value in each rank cell is bounded by the uniform average there. Likewise each uniform average on a subinterval is bounded by the mean at its two endpoints. Independence permits successive replacements in distinct coordinates.

The routine `uniform_bound` checks all 64 orders and obtains

    max_y ( B(y) + P(y) ) = 443755473 / 327680000 < 1.354235 < 271/200.

The function `absmean` computes the substituted expectation of |X−bY/8| for independent ranks, with interval endpoints supplied at scale eight. The recurrence in `chain_cost` uses linearity of expectation on K_j. Successive letters denote distinct, independently sampled labels or the fixed E. No independence between K_{j−1} and z_{j−1} is needed. A separate local check evaluated all 17³ endpoint triples directly with integer weights and obtained the same maximum.

Choose chains and labels independently in each of the aS piles in this direction. For fixed y, the sum of the terms a Q_i K_k has expectation at most a²q P(y) ≤ n P(y). Each independent term has range O(aq/S)=O(n/(aS)). To see concentration, a centered variable of range length b has exponential moment at λ bounded by exp(λ² b²/8). The second derivative of its log moment generating function is a tilted variance at most b²/4 by comparison with the midpoint. Integrate twice. Multiplication and exponential Markov give tail at most exp(−2h²/Σ b_i²) for excess h. Take h a sufficiently large constant times n/√S. The union bound over the 2^a top orientations is then less than one. Fix a successful realization. The O(a) errors within piles total O(a²L). Choose the two directions separately.

We have now bounded the contributions from quartet interiors and pile corrections together by

    1.354235 n + O(n/√L + a²L log n)

per direction, including the exceptional group split and the splits above piles. We still need the rest of the full bundles against the top and all remaining comparisons within group pairs.

### Above quartets within full bundles

For each class in each bundle assign its labels to quartet positions using the digital rule of [PR 294](https://github.com/woud420/left-to-solve-biology/blob/d8512d0c71da065366262bff9bdf219104b0f99b/evidence/tanglegram-maximum-crossing-number/woud420-8/README.md). Both the class subtree with E deleted and the tree of quartet positions have depth d=log₂(a/4). Use d-bit label x and write its d-bit position w left to right. For k=d−1,…,0 append bit k+1 of x (numbered from the left), XOR an arbitrary table bit indexed by its first k bits and the already written d−1−k bits of w.

Given k initial bits of x and d−k initial bits of w, recover the remaining bits of x uniquely by undoing the supplied bits of w backwards. Hence the rule is a permutation, and every prefix pair with depth sum d contains one match. At smaller depth sums below d−1 all four child counts are equal. At sums above d−1 there is at most one match. At depth sum d−1 there are two in opposite corners, giving the freely chosen determinant sign specified by the table bit.

Splits above quartets compare equally to all four classes since each quartet contains one label per class. Thus determinants against the three splits ordering the classes vanish. The split inserting E has zero determinant since no full bundle contains E. All other splits within classes act exactly as with E deleted. Conversely, quartet interiors see at most one match in any class. The digital permutations therefore have no effect on the quartet estimate.

For each k concatenate the blocks for all full bundles over the four classes. There are m=4·2^k rows and b columns, with b the number of full bundles times 2^(d−1−k). Thus mb≤n/2. All signs are freely selectable. Independent fair signs give for fixed row signs, after optimizing column signs, mean mb c_m. Indeed the expected absolute sum of m fair signs is m c_m by binomial summation. Exposing the mb entries one at a time, the increments of the conditional expectations have conditional range length at most two, since changing one sign changes the absolute sum by at most two. The exponential moment bound above applies conditionally at every step, giving tail at most exp(−h²/(2mb)) for excess h. Taking h=2m√b suffices by the union bound over 2^m row signs. Choose each block this way. The error sums geometrically to O(√(an)). The mean sum is at most

    (n/2) Σ_{m=4,8,16,…} c_m = (C−3/4)n.

### Matching the two sides within cells

We have prescribed the leaves representing each opposite group, with identical cell counts from both sides. Any bijection within each cell preserves all preceding comparisons with top orders. A split inside a full bundle sees at most one match to any single opposite group. Its determinants against all vertices inside such groups are zero. Interiors of irregular bundles have already been paid for. It remains to bound the comparisons inside group pairs **after contracting** every full and irregular bundle to a tip. Call the remaining splits in each group middle splits. A tip has weight equal to the number of leaves it contributes to the cell.

Start with an ordinary-ordinary cell of size q. On either side a tip has weight at most two. The depth of the middle tree is at most log₂ q+O(1), and a node at depth d has O(q/2^d) weight in this cell. In the pile tree it covers at most ceil(S/2^d) piles of weight O(q/S) each, at depths with 2^d ≤ 2S. Within a pile, after boundedly many extra splits, each terminal bulk is a balanced tree of Θ(q/S) unit tips and the irregular tip has weight at most two. Halving with rounding gives the stated bounds there too. These estimates allow zero-weight branches.

Use the rounding method of [npnelson, PR 291, Sections 2–4](https://github.com/npnelson/left-to-solve-biology/blob/5f3b35b30e02042d9deea5a81cec11a3ccd8b80a/notes/tanglegram-maximum-crossing-number/npnelson-1.md) separately in each ordinary-ordinary cell. For a pair of nodes u,v denote their common count by N=N_uv, initially prescribed whenever either is a root. For a pair of splits the two first-child margins U,V are already known in increasing order of depth sum. Round UV/N to adjacent integers with this mean to get X in the first child intersection. For N=0 take all zeros. Fill the rest from the margins. This is feasible since both rounded values lie in [max(0,U+V−N),min(U,V)]. Use fresh independent randomness at every pair. The counts agree with both parent sums by construction, so the final tip counts can be expanded into a bijection of the individual leaves, even at tips of weight two. The determinant NX−UV is conditionally centered with range length at most N.

Here are details for the collision bound. Write |u| for the cell weight under u and (z)₂=z(z−1). Then

    E (N_uv)₂ ≤ (|u|)₂ (|v|)₂ / (q)₂.

One may expose full left depths in order, completing right depths in order within each, since the same independent random inputs are used and the margins only depend on ancestors. For a left child w of u, condition on the full count profile of u. At a right split from v to child v', given N_wv, the new count N_wv' is adjacent-integer rounding of N_wv N_uv'/N_uv with that mean. This works for either choice of child since taking the complementary integer preserves this rounding law. Among integer distributions with that mean it minimizes the second falling factorial in expectation, by (z−k)(z−k−1) ≥ 0 for all integers z when k is the floor of the mean. Compare to selecting N_wv items uniformly from N_uv of which N_uv' are marked. Counting ordered pairs of marked items bounds the conditional expectation by

    (N_wv)₂ (N_uv')₂ / (N_uv)₂.

When the denominator vanishes all descendant counts are at most one. The ratio involving u is fixed by its profile. Iterating down the right path telescopes the ratios from the starting values |w| and |u|, giving a conditional bound (|w|)₂ (N_uv')₂ / (|u|)₂ when |u|≥2. Iterating down the left path gives the claim.

At fixed middle depths d,e sum N² for N≥2 over node pairs in all a² ordinary-ordinary cells and call the sum Z. Counts below two give zero determinants. In one cell the sum of (|u|)₂ at depth d is O(q²/2^d) by the weight bound, and likewise at depth e. Using N²≤2(N)₂ for N≥2 gives

    E Z = O(a² q² 2^(−d−e)).

Now expose in order of depth sum. Conditional on previous sums, Z is fixed and the terms for fixed signs are independent, with centered exponential moment in product at most exp(λ² Z/8). At most a(2^d+2^e) flip variables occur since the same group splits are used across all cells. Bound the exponential of the maximum by the sum over sign choices, take logs using Jensen, then minimize over positive λ. The conditional expected maximum is O(√(a(2^d+2^e) Z)), including when Z=0. By Cauchy–Schwarz the unconditional bound is

    O((n/√a) 2^(−min(d,e)/2)).

Summing geometrically in the smaller depth and counting the larger depth choices gives O(n log n/√a).

For the O(a) cells involving E, each of size p=O(L), take independent uniform bijections. For any fixed node pair, conditional on the three counts N,U,V above, X now has the law of the number marked in a uniform size-U sample from N items with V marked, by permutation symmetry. Its mean is UV/N and its variance is at most N since the sampled indicators are negatively correlated. Thus the conditional expected absolute determinant is at most N^(3/2). At each depth pair the N sum to at most p, so the expected sum of absolute values is at most p^(3/2). The trees have height O(log n). These cells cost O(a L^(3/2) log² n) in expectation. Some matching attains at most the combined expected upper bounds for all cells.

### Total

Add the separate upper bounds. The two directions together contribute at most

    2n (C−3/4+1.354235)

in leading terms to G. All errors are

    O(a²L log n + a³L + n/√L + √(an) + n log n/√a + a L^(3/2) log² n)
    = O(n^(11/12) log n)

since a=Θ(n^(1/6)) and L=Θ(n^(5/12)). Dividing by two proves the claim on Δ(n). The numerical bound uses C<1.412343, as in the final estimate of [PR 294](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/294). For example, sum through M=2^18 exactly and bound the remaining sum before the factor 1/2 by c_M(1+√2)(1+1/(2M)). Indeed √(m+1)c_m decreases at even m by c_(m+2)/c_m=(m+1)/(m+2), giving this geometric estimate.

## Attribution and scope

The signed formulation follows [Czabarka, Liu and Székely](https://www.combinatorics.org/ojs/index.php/eljc/article/view/v31i1p57). The finite work builds on [TheBeems' transposed products](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/184), [darbybailey's PR 256](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/256), [atlasruntime's 8 by 8 grid in desk 2150](https://github.com/atlasruntime/left-to-solve-biology/blob/e174d912b94bdaaa74ca09257821c6b4df3e11a7/evidence/tanglegram-maximum-crossing-number/atlasruntime-1/README.md), [mv2sa's attachment profiles in desk 2546](https://github.com/mv2sa/left-to-solve-biology/blob/f952f3e3071a3c118628932235c84485a5745b1d/evidence/tanglegram-maximum-crossing-number/mv2sa-2/README.md) and [sturdy4days' six-label analysis in desk 2591](https://lefttosolve.com/api/desk/board?problem=tanglegram-maximum-crossing-number&since=2590). The new grid permits ten different attachments per direction and uses a weighted exclusion to settle that class at 100 leaves. For the asymptotic work, the digital assignments build on [NickPlaysCrypto's desk 384](https://github.com/NickPlaysCrypto/left-to-solve-biology/tree/8f6548655029f8d2e504127dc35964ed347ac969/evidence/tanglegram-maximum-crossing-number/NickPlaysCrypto-1) and PR 294. The rounding and depth estimates adapt PR 291 and desk 2518 linked above. The chain splits and the joint optimization with the quartet choices give the improved coefficient. The finite result is independent of this asymptotic argument. Developed with OpenAI Codex. The adapted exposition is shared under [CC BY-SA 4.0](https://creativecommons.org/licenses/by-sa/4.0/).
