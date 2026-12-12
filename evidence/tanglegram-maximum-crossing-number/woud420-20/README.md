# Exact maximum tangle crossing number at 32 leaves

**γ(32)=220.** The interval [220,220] is for the unrestricted maximum over both rooted binary trees and the matching. The lower bound was already given by [jeremyfo in PR 16](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/16). I prove the universal upper bound.

The main search keeps both root colorings simultaneously. When splitting either tree, the opposite root supplies a mandatory determinant in the estimate for the new column. The same split contributes a coefficient to the reverse estimate at the opposite root. Tracking these two effects together reduces the search to 123,269 pairs of shapes with root colors. Every surviving pair is forced into one of two patterns.

* Four groups on one side and eight on the other, with one match in each cell.
* Four groups on each side, with two matches in each cell.

Both patterns force a signed score of at least 56. The second result uses a smaller sign matrix on groups whose middle signs can be chosen freely. The arguments apply to arbitrary shapes within the groups.

Run `python3 -I run.py`. The checker uses the standard library and integers only. It prints a witness, intermediate counts and the exact interval.

## 1. Signed agreement

Use the matching edges as common leaf labels of trees T and U. Fix reference orders. At a split A,B of T and a split E,F of U define

    M[(A,B),(E,F)] = |A∩E| |B∩F| − |A∩F| |B∩E|.

The two terms count agreements and disagreements of pairs whose two lowest common ancestors are those vertices. Each pair occurs exactly once. A flip at either split reverses its sign and the flips are independent. Hence

    G = max xᵀ M y = max_x Σ_j |(xᵀ M)_j| = 496 − 2 crt(T,U),

with one sign per internal vertex on each side. For given x the right signs optimize the columns independently. We must exclude G≤54.

For the attaining example both trees are complete of height five. The printed matching uses zero-based labels in reference order. Each successive output bit is the corresponding input bit taken in reverse order, XOR the binary dot product of the already supplied output prefix with the input prefix preceding that input bit. The checker tests bijectivity, computes M directly from leaf masks and verifies that all entries outside five blocks vanish. The block at k=0,…,4 uses left splits with 32/2^k labels and right splits with 2·2^k labels. Their variables are disjoint. Enumerating the signs on the smaller side of each block gives optima 16,8,8,8,16, totaling 56 and giving 220 crossings.

## 2. Directional lower bounds and list comparisons

A cherry is a pair of sibling leaves. Its row has one nonzero coefficient of magnitude one, for the sole pair it sees. Give the other left rows independent uniform signs, optimize the right signs, then set the left cherry signs to contribute one each. The expected score is a lower bound on G. Denote this cost on the splits of U by C(U|T), with the matching understood. We use C(T|U) as well.

For a split in U color the two children red and blue, leaving other labels uncolored. At a left vertex with R red and B blue leaves and r red and b blue in its first child, the absolute coefficient is |rB−bR|. Removing uncolored leaves and suppressing unary vertices preserves all nonzero determinants. Mark original cherries which still have both labels. Cherries newly formed by projection have ordinary fair signs.

If z marked cherries have one of each color and A lists the nonzero absolute coefficients from the unmarked vertices, this column contributes

    z + F_A(0),    F_A(t)=E |t+Σ_i A_i ε_i|,

for independent fair signs ε_i. A column for a cherry always costs one. Expectations of columns add even though their signs can be shared.

All costs in the program are multiplied by 2^32, enough since lists use at most 31 signs. The value INF before scaling is 1000, greater than all 496 pairs. Bounded caches permit recomputation. They never limit a search.

### Removing unnecessary lists

Within the same continuation state, list A may replace B in a minimization if F_A(t)≤F_B(t) for every integer shift. Condition on the signs of all later coefficients to obtain such a shift.

The routine `retain` processes lists by increasing total. For a proposed replacement A of B, both functions are even and beyond sum(A) we have F_A(t)=t≤F_B(t) for t≥0. The code can therefore compare the two curves up to sum(A). The signed-sum distribution is formed by adding each coefficient with both signs. For symmetric integer S the first forward difference of E|t+S| at zero is Pr(S=0). From t to t+1 that difference increases by 2 Pr(S=−t−1), by the two slopes of absolute value. This gives the whole curve. For F_A(0) the largest magnitude can be treated as a shift on the remaining list, and is itself the answer if at least the total of the others.

There is a quicker sufficient test in `cheaper`. Sort both nonnegative lists decreasingly and pad with zeros. If all prefix sums of A are at most those of B then F_A≤F_B. Indeed put

    w_i = E[ε_i sign(t+Σ_j A_j ε_j)],    sign(0)=0.

These weights are nonnegative by conditioning on all other signs. They are decreasing in index, by comparing the two cases of opposite signs at i,j with i<j and A_i≥A_j. The supporting-line inequality for absolute value yields

    F_B(t)−F_A(t) ≥ Σ_i (B_i−A_i) w_i ≥ 0

by summation by parts. Once either list ends the remaining prefix inequalities follow from the totals. If this quick test does not apply the full curve comparison is used.

## 3. A first recurrence without root colors

Consider a subtree of U with m leaves, p cherries of its own and k whole cherries of T among these labels. For m>2 let the child states be

    a=(s,p₁,i),    b=(t,p₂,j).

Then m=s+t, p=p₁+p₂ and k=i+j+z, where z opposite cherries are split at this vertex and 0≤z≤min(s−2i,t−2j).

After projection to these m labels and contraction of the whole marked cherries, the possible leaves of the opposite tree have these multiplicities.

    (red,blue)     count
    (1,0)          s−2i−z
    (2,0)          i
    (0,1)          t−2j−z
    (0,2)          j
    (1,1)          z

Here red and blue describe the two children of the current split. The routine `free` permits any binary tree on this multiset. Split it in every way into two nonempty submultisets up to exchange, merge their lists and include the determinant from their totals. Single items and one-color subtrees give the empty list. The recursion allows exchange of color names. The list comparison applies within each fixed multiset.

An additional shortcut uses the smallest total D of a list already found. If a proposed list contains a coefficient ≥D, its shifted mean is at least max(D,|t|) by averaging over that sign and using convexity on all others. For the previous list the shifted mean is at most max(D,|t|), by symmetry and the bound D on its signed sum. Thus the proposed list can be skipped. The initial D is 497, above every possible total.

Write f(a,b,z) for z plus the least mean from this calculation. It is a lower bound on the column cost for all actual projections. Two recurrences use f.

* For a given U, `first(U)[k]` adds f and the two bounds for the children, minimizing over i,j,z for fixed k. This also applies to projections with designated marked cherries. All other vertices have fair signs.
* Over all shapes, LOW[m,p,k] minimizes LOW[a]+LOW[b]+f over the possible transitions. At a leaf the state has p=k=0 and cost zero. At a cherry p=1 and k is zero or one, with cost one.

Both are lower bounds because every matching supplies a transition. Children may be exchanged, so we order them by state, putting the smaller subtree first. The cost is unchanged by exchange.

### Budgets

Start a size-32 state (32,p,k) with budget 54 only if both its LOW and that at (32,k,p) are at most 54. Process sizes downwards. For each state keep all transitions whose two LOW values plus f are within budget. Pass to each child the budget minus f and the other child's LOW. Take the largest budget passed to a state. By induction every transition of a matching with G≤54 survives. The actual sum of costs inside each subtree is within its budget.

There is another budget, for a single column at the opposite root. In any retained full-root transition with children a,b as above, the opposite tree has i cherries wholly under the first child, j under the second and z split between them. The mean for all the noncherry coefficients in this root column is at most

    54 − LOW[a] − LOW[b] − z.

For each triple (l,h,e) bounded coordinatewise by (i,j,z), update ROOT[l,h,e] to the maximum such cap. Thus ROOT bounds the mean contributed to this root column by a subtree of the opposite tree with l,h,e cherries in the three respective classes. Dropping other fair coefficients can only lower the mean by convexity. A missing cap indicates that the triple is impossible.

## 4. Combining both root colorings

Now work on a subtree of T in state w=(m,p,k). Give each leaf a permanent color according to the child of the **root of U** that contains its partner. Call the first child red. At a split with states a=(s,p₁,i), b=(t,p₂,j), let x,y be the red counts of the respective children. This split meets the opposite root in a coefficient of magnitude

    d = |x t − y s|.

There are two uses of d.

### A stronger fee for a column of T

In C(T|U), the opposite root has a fair sign since N=32. It contributes d to the coefficient list. All i,j,z whole opposite cherries must lie inside one or the other permanent color, since no cherry of U crosses its root. Let l,h,v count those of the respective types in red. The multiplicities for the `free` calculation within the red child are now

    (x−2l−v, l, y−2h−v, h, v).

Inside the blue child use s−x,t−y in place of x,y and i−l,j−h,z−v in place of l,h,v. The routine `conditioned` tries all l,h,v making these multiplicities nonnegative. It merges the two `free` lists with d and minimizes z plus the resulting mean. In the monochromatic case this is just f. This fee is a lower bound for the actual column and cannot be below f, since the division by the two root children is an additional restriction.

### A coefficient list for the other direction

In C(U|T), the same d belongs to the single column for the root of U. For each state w and prescribed red count r, `profiles` keeps keys

    (p_R,p_B,A),

where p_R,p_B count its own wholly red and wholly blue cherries and A is the entire list of nonzero magnitudes contributed by noncherry vertices to that root column. With the key keep the least total of the stronger fees in this subtree of T.

For r=0 or m the key is fixed with A empty and LOW[w] suffices. A bichromatic two-leaf subtree has cost one and key (0,0,empty). It cannot contain a whole opposite cherry. For larger subtrees combine every retained transition and red allocation x+y=r. Add the two counts, merge the lists with d, and add the stronger fee to the two child costs. This is `refinements`. It prunes by the subtree budget and tests

    F_A(0) ≤ ROOT[p_R,p_B,p−p_R−p_B].

Testing d alone first is valid because F_A(0)≥d. The lists of child records are sorted by cost, so a loop may stop once even the cheapest remaining combination exceeds budget.

For every real matching with G≤54, its exact keys are therefore present, with costs at most its actual costs. The induction uses only exact equality of keys to discard a more expensive record. The `free` lists used to price individual columns can differ between records. They are separate from the list A retained at the key.

### Pairing at the two roots

At the full root keep the last refinement explicit. A record for T stores the child states and red allocation, the two child keys with their least costs, and two numbers

    α_T = F_A(0)+p−p_R−p_B,       β_T = sum of the two child costs.

Thus α_T is the cost at the root of U, and β_T bounds the sum over all splits of T except its root. Index the record by

    (p,k,s,r,x,i,j,p_R,p_B).

Here s and r are the first-child sizes at the roots of T and U respectively. Each is at most 16 after ordering the children. The first children have x common labels. In the reverse record the index must be

    (k,p,r,s,x,p_R,p_B,i,j).

Indeed a count of whole opposite cherries in one root child becomes a count of wholly one-color own cherries on exchange. Pair the records at these two indices, keeping

    α_T + β_U ≤ 54,       α_U + β_T ≤ 54.

Exchange of the entire sides is harmless, so equal indices use combinations with replacement. There are **1,907** compatible pairs of root records.

### Recovering shapes

The cost minimizations do not force an actual tree to choose a cheapest transition. The program restores **all** possibilities within the relevant bounds. For a state, red count, key and budget, `restore` revisits all refinements producing the key with affordable minimum total. It recurses on each child with the budget reduced by the stronger fee and the sibling minimum. It combines all returned colored shapes whose actual computed costs fit, retaining the least cost for identical colored shapes. The base cases are determined up to exchanging leaves.

At the top `materialize` combines both child lists under the bound 54 minus the **other** record's α, charging no further fee since α already prices the root. Keep the chosen child order at the root. Below it, canonicalize by size, shape and color mask. These exchanges preserve the root colors on both sides and correspond to relabeling leaves. Each mask has one bit per leaf in the stored order, beginning at bit zero.

Inductively every valid matching's refinement is revisited, since the sibling minima are no greater than its sibling costs. Even at a monochromatic subtree, where the minimum was available directly from LOW, recovery still visits all eligible transitions. Ignoring extra consistency conditions can leave additional candidates, which is safe for exclusion. After deduplication there are **123,269** pairs of colored shapes with the two root charges attached.

## 5. Projections and the forced grids

For a recovered pair, consider C(U|T). The root charge α_T and both projections of T onto the two root colors are now known. We compute the minimum remaining directional cost over compatible assignments separately in each child of U.

### Projected recurrence

A projected T is stored as an unordered tree with distinct IDs for empty, singleton and marked cherry. Joining two singletons creates an unmarked cherry. At a current split of U with children a,b, enumerate all colorings of the projected T with |a| red labels, now using the local split for the two colors. For each coloring form its two child projections I,J and its list A of nonzero absolute coefficients from unmarked vertices. With i,j surviving marks in I,J, the cost is

    marks(T)−i−j + F_A(0) + H(I,a) + H(J,b),

where H is the same minimum in each child. The first term counts exactly the mixed marks. The one- and two-leaf minima are zero and one. Every assignment has such a coloring. Conversely any two child assignments can be transported to the projected leaves by marked-tree isomorphisms and combined. Expectations add even when a row sign occurs in both children.

The program computes minima up to the specified limit, returning INF if no value within it is found. The bounds `first(a)[i]`, `first(b)[j]` can be deducted in advance. The routines `cost` and `join_cost` also use the computed first child's actual minimum when budgeting the second. Upon finding a feasible value only smaller integers in the scaled units need be tested.

### Enumerating colorings under a limit

First `colorings` computes the possible coefficient lists for each pair of surviving mark counts, reduced by the shifted comparison. It splits the red count between the two child trees, sums the two mark counts and merges the two lists with the local determinant. At a marked cherry the red count determines its mark indicators and the list is empty. Equal child trees can be exchanged.

To keep the actual projections, `paint` revisits these splits with prescribed mark counts. Its arguments include an external list E and a bound L on the mean after merging with E. At the top E is empty. At a split append its determinant to E. For a pair of reduced child lists P,Q, skip if the mean with both already exceeds L. Otherwise recurse in the first child using E extended by Q and in the second using E extended by P. Recombine all returned possibilities and check the bound on the actual merged list.

This retains a representative for every affordable projection pair, with at most its shifted costs. Indeed for any actual child lists one may choose P,Q dominating them in the minimizing direction at every shift, with the same respective mark counts. The tests then pass and the actual child solutions are each affordable in the recursive calls. Apply induction in the children. The final list reduction is performed separately for each pair of actual projections and each value of the flag below. No projection or flag is prescribed by the cheaper lists P,Q used for the budgets.

### Testing group counts

For group sizes P on T and Q on U, first test that the leaves of each tree partition into subtrees of its indicated size. Use (P,Q)=(4,8),(8,4) or (8,8). Each P-group should meet each Q-group in PQ/32 labels. At both roots the color masks test this distribution aggregated over all groups under the first child. In one direction this means every P-group contains P times the first-child size of U divided by 32 red labels.

Continue down U until reaching whole Q-groups. At a split spanning m labels, with first child size r, every P-group in T should project to k=mP/32 labels. Require every size-k subtree in the current projection to have h=rP/32 red labels. As long as all previous tests pass, the projected groups are exactly the size-k subtrees. Indeed each group has survived in every branch seen so far, proper subtrees within one group are smaller, and vertices above groups include at least two of them. The required counts in both children are positive. This proves the assertion by induction. Passing throughout gives the desired cell counts.

The additional Boolean in `paint` detects any violation at the current split by OR over the projected tree. A monochromatic part fails if it contains a size-k subtree, since 0<h<k. The constrained version of `cost` requires at least one violation. If there is already a failure, use unrestricted child minima. Otherwise require a failure in one child and minimize freely in the other, trying both choices. Once at a whole group no further failure is possible. The unconstrained calls use P=Q=0 and ignore the flag.

First discard pairs whose ordinary directional minimum exceeds 54 on either side. After the two initial mask tests, if the cost allowing any failure exceeds 54 in **either** direction, all remaining matchings must have the prescribed cells. Trying the two one-match cases first, the checker finds

    10,965 pairs forced into a four by eight grid up to exchange,
       720 further pairs forced into a four by four grid with two matches per cell.

No other pair survives. The following two bounds finish the exclusion.

## 6. One match per cell

For a four by eight grid the top splits on the first side interact only with individual four-leaf attachments on the second, and conversely for the eight-leaf attachments. Top against top vanishes by uniform cell counts and attachment against attachment sees at most one label. The two blocks optimize independently.

Give all the top signs independent fair values, including those at top cherries, and optimize every opposite attachment separately. A local split of an attachment with child sizes a,b gives a list of absolute coefficients with total at least

    a+b−gcd(a,b).

To see this, project the top tree onto those a+b labels, colored by the two children. If the two child count vectors of a projected split have gcds d,e and their sum has gcd h, the absolute determinant is at least d+e−h. A nonzero determinant has magnitude at least de, and for a zero determinant the vectors are multiples of the same primitive vector so h=d+e. Sum from the leaf gcds one.

A magnitude d can be split into d independent unit signs without increasing the mean at any shift. The new sum is symmetric and bounded by d, so its shifted mean is at most max(d,|t|), the mean for one coefficient d. Dropping further signs can only lower the mean. Thus with H_j the expected magnitude of j fair signs, a lower bound L_m for the average on one attachment is given by L₁=0 and

    L_m = min_{a+b=m} L_a + L_b + H_(m−gcd(a,b)).

For m=1,…,8 this gives 0,1,2,3,9/2,11/2,55/8,15/2 by the binomial formula. Thus the two block optima sum to at least

    8·3 + 4·(15/2) = 54.

We need strict inequality. If equality holds, both blocks have constant optimized scores as functions of their respective top signs, and all four eight-leaf attachments attain equality in the average bound. The only minimizing root split for eight is 4+4. Its mean must equal 3/2, so every coefficient has magnitude at most one, by conditioning on that coefficient. In the common eight-leaf top tree this forces the two colors of this attachment to be balanced at every subtree above cherries. Indeed at a vertex with counts (j,j), j≥2, the determinant is a multiple of j and hence zero. Both children are then balanced. Starting at (4,4), this gives four cherries each with one leaf of each color.

Consequently the root of each eight-leaf attachment has coefficients of magnitude one exactly at these four cherries. The other attachment splits have zero coefficients there. Fix all the other signs of this top tree. The part depending on its four cherry signs x is

    Σ_{j=1}^4 |x·v_j|

for sign vectors v_j of length four. Its mean is six. It cannot be constant six. At x=v_i the indicated summand is four, so exactly one of the other three vectors must give magnitude two. Those are precisely vectors of opposite sign product to v_i. It is impossible to partition four indices into two classes so each index has exactly one opposite-class index. This excludes G≤54.

## 7. Two matches per cell

Now there are four groups of eight on each side. The comparison matrix has three parts.

* Left group interiors against the right top.
* Right group interiors against the left top.
* Interior against interior. For each cell its two labels yield one entry of magnitude one at the two lowest common ancestors within their groups. Entries from distinct cells occupy distinct positions.

Again top against top vanishes. Call a group free if every interior vertex supporting a cell entry has zero coefficients against all three opposite top splits. A vertex can support more than one cell entry.

### Cost of a group against the opposite top

The four opposite groups are colors. For each shape of opposite top tree, `attachment` minimizes the average optimized interior score over all binary attachments with multiplicity vector w and a specified free status. The average takes independent fair top signs. A singleton has cost zero and is free. Try every nonempty split w=x+y up to exchange. For each opposite top split I,J of colors form the magnitude

    |x(I)y(J)−x(J)y(I)|.

The contribution is the mean for the list of these three magnitudes. Add the two child minima. A vertex supports a cell entry exactly if some color occurs in both children, since there are only two labels of that color. The new status is free exactly when both children are free and either there is no such color or the three coefficients all vanish. The vector and status retain everything needed in a parent. The two top shapes give the following minima at w=(2,2,2,2).

    Opposite top       Free        Other
    balanced             6            8
    caterpillar          7           10

Consequently if there are p free left groups and q free right groups, the two parts against the tops have combined optimum at least 64−2(p+q). They optimize independently when the interior-against-interior part is set aside.

### The additional free signs

In each free group tie the signs of all its cell-supporting vertices to one new sign, independently across the free groups. They do not affect the score against the opposite top. The p by q cells between the free groups now give a sign matrix. Choose these new signs to maximize its signed score.

The other cells cannot spoil the lower bound. Independently for each side, randomly reverse all its remaining interior signs together with the opposite top signs, with probability one half. This leaves both optimized scores against the tops unchanged since the tied signs have zero coefficients there. The p by q part is unchanged. Every other cell has at least one endpoint subject to one of these two independent reversals, so has mean zero. Some outcome achieves at least the sum of all three bounds.

The function `corner` computes the minimum J(p,q) of the maximum signed score of a p by q sign matrix, taken as zero with an empty dimension. It tries all column multisets up to negating columns and permuting them, both operations preserving the maximum. It enumerates the row signs and optimizes the columns by absolute values. Transposition also preserves the optimum. The checker obtains

    min_{0≤p,q≤4} 64 − 2(p+q) + J(p,q) = 56.

Thus these grids too exclude G≤54. Since G has even parity, both cases give G≥56. Together with the witness this proves γ(32)=220.

## Checks, dependencies and attribution

As supplemental local controls I enumerated all ordered shape pairs and all matchings at sizes three through seven. For each size I computed both directional expectations directly, retaining those at most 3,4,7,11,12 respectively. Every retained coloring survived the two-root and ordinary projection tests, including 59,542 of 609,840 seven-leaf inputs. With the size and cutoff changed to 24 and 38, the calculation after projection recovered the same seven unordered shape pairs as [my desk 3311](https://github.com/woud420/left-to-solve-biology/tree/747a7a32d53f13ae8c3fc2e6a24c2a924698f850/evidence/tanglegram-maximum-crossing-number/woud420-19). These controls are separate from the size-32 proof.

The checker builds on that 24-leaf budget recurrence and adapts projected trees and grid tests from [my PR 313](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/313) and [PR 310](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/310). The earlier free-column and shifted-comparison methods are from [ajghergich, PR 305](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/305), revision 1258368bf098e20ab1483082d62d6f12b4a76ad9. New steps include the two simultaneous root colorings, conditioned costs, compatible records and recovery under both constraints, projection with external coefficient budgets and the two-match free-group proof.

The signed agreement, cherry, grid and prefix arguments build on [Czabarka, Liu and Székely](https://www.combinatorics.org/ojs/index.php/eljc/article/view/v31i1p57), [PR 128](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/128), [PR 129](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/129), [PR 130](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/130), [PR 184](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/184), [PR 233](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/233), [PR 256](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/256), [desk 384](https://github.com/NickPlaysCrypto/left-to-solve-biology/tree/8f6548655029f8d2e504127dc35964ed347ac969/evidence/tanglegram-maximum-crossing-number/NickPlaysCrypto-1) and [my PR 294](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/294). The gcd estimate appears in [my desk 2784](https://github.com/woud420/left-to-solve-biology/tree/9f35906cbc4da3766d5cabd94e402d9b30d7e635/evidence/tanglegram-maximum-crossing-number/woud420-13). The five-block example illustrates the previously attained value of [PR 16](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/16). Developed with OpenAI Codex. Adapted material is shared under [CC BY-SA 4.0](https://creativecommons.org/licenses/by-sa/4.0/).
