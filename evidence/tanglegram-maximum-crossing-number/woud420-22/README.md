# Witnesses at 192 and 288, sharp asymptotic grid bounds and extremal classifications

The certified interval **[20334,20334]** is the minimum crossing count of the emitted 288-leaf tanglegram. The other new witness has **8959** crossings at 192, improving on 8958 in [darbybailey, desk 2157](https://github.com/darbybailey/left-to-solve-biology/tree/981f0a6d1887cacadcfc5f6b5c7aaff451beeef8/evidence/tanglegram-maximum-crossing-number/darbybailey-3). These are lower bounds on the unrestricted maxima.

The construction uses a mixture of small trees on twelve colors. I give a general equality criterion for the attachment bound and sharp asymptotic corrections when the size m is not a power of two. Above the interpolated baseline L(m) the smallest asymptotic coefficient of √m is about 0.095406 for a fair random top order. It is **0.196188 to six decimal places** for the best shared top order, even allowing arbitrary mixtures of attachments. Both sharp examples occur at three times powers of two.

I also determine **every maximizer** in three families, including exact counts of permutations. The witness values 948 at 64 and 3934 at 128 were known from [NickPlaysCrypto, desk 384](https://github.com/NickPlaysCrypto/left-to-solve-biology/tree/8f6548655029f8d2e504127dc35964ed347ac969/evidence/tanglegram-maximum-crossing-number/NickPlaysCrypto-1).

1. At 64, take arbitrary matchings. Require on each side four disjoint 16-leaf clades each splitting 8+8, with either upper shape and arbitrary subtrees.
2. At 64, take four groups on one side and eight on the other, two matches per cell, with all tree shapes and assignments allowed.
3. At 128, take eight groups per side, two matches per cell, again with all tree shapes and assignments allowed.

A clade consists of all leaves below a vertex. The groups in a grid are clades partitioning one side. A cell consists of the matches between one left and one right group.

**Classification.** At 64 the maximum in each of the first two families is 948, with exactly the same extremizers. At 128 the maximum in the third family is 3934. In every case both trees must be complete. Write their heights as h and identify leaves with h-bit strings in fixed reference orders.

* Every box specified by a left prefix and a right prefix of total length h must have one match.
* For every pair of depths totaling h−1, record in each box whether its two matches join corresponding next bits or opposite next bits. This gives a sign matrix, one sign for each pair of prefixes. Transpose if necessary to put the smaller dimension first. With one, two or four rows, its columns must use all sign patterns **up to negation**, equally often.
* At 128 the additional eight by eight middle matrix must have orthogonal columns.

Conversely all such choices give maximizers in the stated families. The last section counts the permutations without quotienting by tree automorphisms. The unrestricted maxima remain open.

[My desk 3447](https://github.com/woud420/left-to-solve-biology/tree/63ed7fcf1f9b9228e8f09df524198d128b41be1b/evidence/tanglegram-maximum-crossing-number/woud420-21) bounded the maxima in families 1 and 3. The new issue is rigidity **at** the optimum. In family 1, a strengthened sign inequality using a random matching rules out every nonuniform table of intersections. In families 2 and 3, the analysis forces every group to split into two full attachments. The sign criterion, the orthogonal middle matrix and the enumeration then follow independently of the shape searches.

Run `python3 -I run.py`. This uses standard-library integers, including for all comparisons of expectations. The last line is the interval for the 288-leaf witness. The proofs below include the necessary facts and adapted methods from desk 3447.

## Signed score and the four witnesses

Use matches as common leaf labels. For reference child orders, a left split A,B and a right split E,F give the entry

    M[(A,B),(E,F)] = |A∩E| |B∩F| − |A∩F| |B∩E|.

It counts agreements minus disagreements of pairs with those two lowest common ancestors. Every pair occurs exactly once. Flipping either split reverses this contribution, and the flips are independent. Therefore

    G = max xᵀ M y = binom(n,2) − 2 crt,

where each sign is ±1. A fixed sign vector on one side lets the other side optimize each sign independently, giving a sum of absolute dot products. In particular G has the parity of binom(n,2).

### The 192- and 288-leaf witnesses

The two trees for each size are printed in nested binary arrays with common integer labels starting at zero, matching equal labels. The routine `exact` checks both label sets, obtains descendant masks recursively and computes all determinants by intersections. In the bipartite graph of nonzero entries it grows each connected component by alternating neighbors until stable. Each component has at most twelve vertices on its smaller side. The code tries **all** signs on that side and sums absolute dot products on the other. The components have disjoint variables, so their maxima add. In increasing order they are

    192     30, 36, 48, 48, 64, 96, 96       total 418
    288     36, 72, 72, 96, 96, 144, 144     total 660.

The identity for G gives 8959 and 20334 respectively.

For construction details, the size 192 example has twelve groups opposite sixteen with one match per cell. At 288 there are twelve groups per side and two matches per cell. Each group splits into two copies, each meeting every opposite group once. The two copies match in parallel or crossed order in a cell according to the sign table in `example288`, using the nonzero square residues modulo eleven off the diagonal of its inner block.

In each top tree on twelve colors, replace the leaves of a complete tree on four tips by triples consisting of a cherry and a singleton. The opposing twelve-leaf trees in `twelve` split off one red leaf of every triple, given by four ternary digits of the code divided down by eight. Inside each color class use `prefix`, which splits every adjacent pair across children and recurses on the representatives. At the blue root the low four bits of the same code specify the pair orientations. The tables were found by finite search. Their quality is verified directly on the trees, independently of how they were chosen.

### The complete-tree witnesses at 64 and 128

At 64 and 128 the routine `witness` takes complete trees, labels their leaves from zero in reference order and constructs a permutation by a digital prefix rule. It checks bijectivity and, at 128, the two-per-cell condition on successive blocks of 16 leaves. Using only that permutation, it builds every determinant directly by intersections of bit sets. For height h the only nonzero entries are in blocks of left and right depths summing to h−1, root depth zero. The checker verifies the other entries vanish. These blocks have disjoint sets of variables. Enumerating the signs on their smaller sides gives optima

    64      32, 16, 12, 12, 16, 32
    128     64, 32, 24, 20, 24, 32, 64.

They sum respectively to 120 and 260, verifying 948 and 3934.

## A general equality criterion for attachments

Consider a fixed binary top tree on m colors and k≥1 binary attachments, each containing one leaf of each color. Use the same top order against all k, allowing every attachment to be flipped independently. Let B be the maximum combined agreement minus disagreement. Write H_j for the expected absolute sum of j independent fair signs. Define

    L(1)=0,     L(2m)=2L(m)+H_m       at powers of two,

and extend linearly between consecutive powers of two.

For every m≥1,

    B ≥ k L(m).                                                     (a)

For m≥5 that is **not** a power of two, I obtain the stronger bound

    B ≥ k (L(m) + √(3m)/24).                                       (c)

At m=1 equality is automatic, and at m=3 it is possible exactly for even k. If m≥2 is a power of two, **attaining (a) is possible exactly when 2^(m/2−1) divides k**. In this dyadic case equality for a given configuration has the following criterion.

* All the trees are complete. Between the top and each attachment every prefix box of total depth log₂ m has one match.
* For each top depth, concatenate the matrices with columns from all k attachments at complementary depth, the two depths totaling log₂ m−1. This matrix has p rows and km/(2p) columns for p=1,2,4,…,m/2. The columns up to negation must be equally frequent.

### The expected score of one tree

Give all top signs independent fair values and optimize the attachments. At a split of one attachment with child sizes a,b, the sum of the absolute coefficients is at least a+b−gcd(a,b).

Project the top tree onto these labels, colored by the two children of the attachment split. Suppress unary vertices, losing only zeros. If the gcds of the child count vectors at a split are d,e and that of their sum is f, the absolute determinant is at least d+e−f. When nonzero its magnitude is at least de, and when zero the vectors are multiples of the same primitive vector so f=d+e. Sum from leaf gcds one.

One coefficient of magnitude j can be replaced by j independent unit signs without increasing the expected absolute score. With the other terms fixed at t the old mean is max(|t|,j), an upper bound for the replacement by symmetry and its range. Dropping further fair terms cannot increase the mean. Thus this split contributes at least H_(a+b−gcd(a,b)) to the expectation.

For n=a+b,

    L(a)+L(b)+H_(n−gcd(a,b)) ≥ L(n).                              (b)

Indeed L is convex. The change of slope between its segments starting at m and 2m is (H_(2m)−H_m)/(2m)≥0. Also L(n)−2L(n/2) is the linear interpolation of H_m,H_(2m) when n/2 lies between m and 2m. Adding one fair sign shows H_(j+1)−H_j equals the probability of zero at j. Hence H_(2r−1)=H_(2r), and H_(2r+2)−H_(2r)=binom(2r,r)/4^r decreases with r. The H values on even indices are concave and the odd values equal the next even values. Therefore H_(ceil(n/2)) bounds the interpolation from above, including m=1 where H₁=H₂. Since n−gcd(a,b)≥ceil(n/2), this and convexity give (b). Induction and linearity of expectation prove (a).

### The square-root correction and the three-label exception

Let K linearly interpolate H at even indices starting from two. This is concave, and at arguments n/2≥2 it bounds L(n)−2L(n/2) from above. The slope on [2r,2r+2] is binom(2r,r)/(2·4^r), at least 1/(4√r) for r≥1. Indeed equality holds at one, and the ratio (2r+1)/(2r+2) of successive slopes is at least √(r/(r+1)) by squaring.

For any unequal split, gcd(a,b)≤n/3 since the two child sizes are distinct positive multiples of the gcd. Thus for n≥5 the slack in (b) is at least

    K(2n/3)−K(n/2) ≥ (n/6)/(4√(n/3)) = √(3n)/24.

Here H_(n−gcd(a,b))≥K(2n/3) by monotonicity and the odd-index rule. To prove (c) for one attachment by induction, an unequal split therefore suffices. For an equal split with n nondyadic, its half is also nondyadic. If the half is at least five, the corrections from the two children suffice by 2√(n/2)>√n. The only remaining case is n=6, where H₃−(L(6)−2L(3))=1/4>√18/24. Summing the expectations gives (c).

At m=3 write the top as (0,(1,2)). An attachment with the same cherry scores three against every top orientation. In either of the other two shapes, its cherry contributes one and the root contributes the absolute sum of the two top signs with a relative sign depending on which of 1 and 2 is the outgroup. The two choices have opposite relative signs. Thus equality at L(3)=2 per attachment holds exactly when the matching cherry is absent and the two other choices are equally frequent.

### Equality in the dyadic mean

If n≥4 is dyadic, n/2 is even, and (b) is strict at unequal splits since H_(n/2+1)>H_(n/2). At equality in the average, every attachment is therefore complete. At a split on n labels with n≥4 the list has total magnitude exactly n/2 by the same strict increase. Every nonzero coefficient is a unit. Otherwise, after splitting the other coefficients into units, replacing a remaining magnitude j≥2 by j units would strictly decrease the mean. The other unit signs can sum to 0 or ±1 with positive probability. At such a shift t with |t|<j the upper bound max(|t|,j) is strict for the j units, since their sum has positive probability strictly inside the endpoints and absolute value lies strictly below its endpoint chord there.

At the attachment root this forces each cherry of the top tree to be mixed, and forces the entire top to consist of such cherries joined by a tree on n/2 tips. Indeed at a vertex with equal child-color totals (r,r), r≥2, the determinant is a multiple of r, so vanishes. Both children then have equal color totals too. This continues down to (1,1), a mixed cherry. The two projected tops for the next recursion are thus the same tree on n/2 tips up to relabeling. By induction both it and the two attachments below this split are complete, satisfying the prefix condition. This gives the full prefix condition, since for a prescribed first attachment bit one may erase the final top bit and use the induction hypothesis. At n=2 the assertion is immediate.

### From prefix boxes to independent signs

Consider any complete trees of height h with the singleton condition at total depth h. At smaller depth sums than h−1 all four child counts agree by subdivision. At depth sums at least h every intersection contains at most one match. At depth sum h−1 each box has two in opposite cells, and its determinant is their sign.

These sign matrices can be specified independently and determine the permutation uniquely. Given a left label x, form the right label y from left to right. For i=h−1,…,0 set the next bit of y to bit i+1 of x, numbered from one on the left, XOR the indicator of a negative sign at the prefixes already known, of lengths i on x and h−1−i on y. Given the first i bits of x and first h−i of y, undo these equations starting at bit h−i of y to recover every remaining bit of x. This proves the singleton condition and, with i=0, bijectivity. The equations also hold for any permutation producing the given signs.

The blocks use disjoint variables, and their expected scores for p fair row signs are the number of columns times H_p. For k attachments summing these means gives kL(m). The optimum equals the sum of the means exactly when each block, with its columns optimized, has constant score over row signs.

### Constancy on the sign cube

For even p let f(x)=|Σ_i x_i| on the p-sign cube. The column score for a column v at x is f(xv), with componentwise multiplication. In the orthogonal basis of sign products χ_S(x)=Π_(i in S) x_i, every coefficient of f at a **nonempty even** subset S is nonzero. Indeed put

    c = ∫₀^∞ (1−cos t) dt/t²,

which is finite and positive by the behavior at zero and infinity. Scaling gives c |z| as the same integral with cos(tz). Multiplying by χ_S and taking the finite uniform average gives, for |S|=2j>0,

    c E[f(x)χ_S(x)] = (−1)^(j+1) ∫₀^∞ (sin t)^(2j) (cos t)^(p−2j) dt/t².

The formula follows by independence in the complex exponential. The integrand is nonnegative and positive on an interval. Odd coefficients vanish by reversal.

Consequently constancy of the sum of column scores forces Σ_v χ_S(v)=0 for every such S, with multiplicities. Symmetrize the column distribution by a fair global sign. Its odd coefficients now vanish too, so it is uniform since the 2^p orthogonal sign products span all functions on the cube. This says exactly that the columns up to negation have equal counts. Conversely these counts clearly suffice by symmetry. With one row the condition is automatic.

At p=m/2 uniform pattern counts imply that 2^(m/2−1) divides k. This also suffices at every smaller p since the number of columns is km/(2p). The digital construction realizes the choices independently. This proves the criterion.

For instance in a complete grid with p and q groups and one match per cell the two directions optimize independently. Top against top vanishes and there are no interior-interior entries. Thus G≥qL(p)+pL(q). For **all** 2≤p≤q equality is possible exactly in dimensions

    (2,2), (2,3), (2,4), (4,4), (8,8).

Indeed (c) excludes any nondyadic size above three. For two dyadic sizes use 2^(q/2−1)≤p≤q and both divisibilities. With a dimension three the other size must be even, and a dyadic size above two needs an even number of attachments, impossible with three. The two directional constructions can be chosen independently since every cell has one match.

## The sharp nondyadic correction, even for arbitrary mixtures

Here is a distinction between optimizing a **single common top order** and averaging over that order. It persists even with arbitrarily many independently optimizable attachments. All results here allow arbitrary binary trees.

* Let F(m) minimize the expected optimized score of one attachment over the choices of top and attachment, with top signs fair and independent.
* Let J(m) be the infimum of B/k over the top, the positive integer k and the list of k attachments. Repetitions are allowed. Equivalently one may mix attachments with arbitrary rational probabilities, maximizing the resulting average score over a common top order.

For g=√(2/π), put

    α = g (√2−1)/(2√3),
    β = α + g (√(8/3)−√2)/√3.

Then along sizes m tending to infinity **excluding powers of two**,

    liminf (F(m)−L(m))/√m = α,           approximately 0.095406,
    liminf (J(m)−L(m))/√m = β,           approximately 0.196188.

Both are limits on the subsequence m=3a where a is a power of two. Either ratio tending to its stated liminf forces m to be of that form eventually. In particular no choice of the number of attachments can recover the smaller of these two asymptotic coefficients for the shared optimization. For a grid with one match per cell this gives the bound G≥q J(p)+p J(q), by the two independent optimizations above.

### Means at three times a power of two

For every power of two a,

    F(3a) = L(a)+L(2a)+H_(2a)
          = L(3a)+(H_(2a)−H_a)/2.                                    (1)

The second identity follows by interpolation. For an unequal root split both child means together cost at least 2L(3a/2)=L(a)+L(2a), while the root costs at least H_(2a). For an equal split with a≥2, apply (1) inductively in each child. Projections of the top onto the child labels have fair independent signs after suppressing unary vertices, which suffices for the separate expectations. The lower bound 2F(3a/2)+H_(3a/2) exceeds the proposed answer by

    H_a−H_(a/2) + H_(3a/2)−H_(2a).

This is zero for a=2 and positive for a≥4 by strict concavity at even indices. At a=1 only the unequal split occurs.

To attain (1), inflate each tip of a complete top on a leaves to three leaves, a cherry beside a singleton. Color one member of each cherry red, the remaining leaves blue. Split the attachment by these colors. At the root, each top triple gives two coefficients of magnitude one, and all coefficients above the triples vanish. The top projected onto red is complete on a tips, and onto blue is complete on 2a. Use the singleton prefix construction inside each attachment child to attain the two dyadic means.

We will repeatedly use the following elementary limit. For independent centered symmetric summands bounded by eight with total variance V tending to infinity, their sum has expected absolute value

    (g+o(1)) √V.                                                      (2)

Indeed the characteristic function of the normalized sum at fixed t tends to exp(−t²/2). Expand each cosine in expectation to second order. The summed fourth-order errors are O(t⁴/V) by boundedness, and the same bound applies to the summed errors of taking logarithms since each variance is at most 64. In the integral formula for c|z| above, the expected integrand for the normalized sum is bounded by min(1/2,2/t²) using its unit second moment. Dominated convergence gives the absolute mean of a standard Gaussian, namely g by direct integration. The Gaussian transform used here follows by differentiating its defining integral and integrating by parts to obtain φ′(t)=−tφ(t), φ(0)=1. This proves (2) along every such sequence, in particular uniformly as V grows. Thus H_j and K(j) are both asymptotic to g√j, including real arguments for K.

Equation (1) gives α along m=3a. To see that other nondyadic sizes cannot do as well, let q=m/gcd(b,m−b) at an attachment root with child sizes b,m−b. The root slack over L(m)−2L(m/2), divided by √m, is at least

    g (√(1−1/q)−1/√2) − o(1),                                        (3)

by K and the gcd bound. For q≥4 this alone exceeds α asymptotically. For q=3 and m outside the family 3a, the larger child is nondyadic, adding at least √2/24 by (c) for the mean. For q=2, both half-size corrections from (c) give √6/24>α. These estimates prove the first liminf and its assertion about eventual size.

### Localizing potentially small scores

We need a stronger exclusion for the second assertion. In what follows a cost coefficient means the mean minus L(m), divided by √m. At an **unequal** split other than q=3 with m=3a as above, the cost coefficient is at least η−o(1) for

    η = g (√(10/11)−1/√2) > β.                                       (4)

Indeed (3) suffices for q≥11. At q=3 outside the exceptional sizes, both children are nondyadic, adding at least α(1+√2)/√3−o(1) to (3) by the first liminf. At q=4 both are again nondyadic, adding at least α(1+√3)/2−o(1).

For 5≤q≤10 write the child sizes as id,jd with i+j=q and i,j coprime. If d is nondyadic then the larger child is nondyadic. If d is dyadic and some child is nondyadic, that child's multiplier is at least three. Thus whenever a nondyadic child occurs, we gain at least α√(3/10)−o(1) over (3). Otherwise i,j must be 1 and either 4 or 8 up to order. Then the slope increase of L at 2d gives

    L(id)+L(jd)−2L(m/2) ≥ d (H_(2d)−H_d)/(2d).

Indeed the distance of 2d from the nearer endpoint is d and the remaining slope changes are nonnegative. Dividing by √m gives at least the same α√(3/10)−o(1). This gain plus (3) at q=5 exceeds η, proving (4).

In fact on all nondyadic sizes outside 3a the liminf of the F coefficient is at least η. If smaller, this positive liminf λ is attained in the limit along a subsequence of minimizing trees with equal splits by (4). The half sizes are still outside 3a and nondyadic, giving λ≥√2 λ by (b), impossible. As J≥F this also excludes these sizes for the second assertion.

Now fix m=3a with a dyadic, tending to infinity. For an equal root split the baseline 2F(3a/2)+H_(3a/2) has cost coefficient tending to

    δ = α + g (1−1/√2 + √(3/2)−√2)/√3.

We have δ<β. However

    δ + min( (η−α)/√2, √2(δ−α) ) > β.

If one child splits unequally with q other than three at its own root, use (4) in that child instead of α. If both children split equally, use δ in both. The displayed inequality therefore shows that **every attachment with coefficient below β** has, for all sufficiently large a, one of the following two forms.

1. Its root splits a against 2a.
2. Its root splits equally and at least one child splits a/2 against a.

All constant comparisons here can also be checked after canceling g. For instance η/g lies between 0.2463 and 0.2464, β/g between 0.2458 and 0.2460, and δ/g between 0.1792 and 0.1794, by squaring rational bounds for the radicals.

### A bias at three-leaf clades

Fix an attachment split coloring its labels red and blue, and consider its coefficient list on the corresponding projected top. Give this split the reference order red first. For any coefficient of magnitude j≥9, write j as a sum of integers between four and eight. Replace its signed term by the sum of these parts, each given its own independent fair sign. Such a decomposition exists by repeatedly removing four. Leave smaller magnitudes intact. This replacement cannot increase the fair absolute mean by the same symmetry and range argument as for unit coefficients. Write V for the new variance, the sum of squares of the resulting magnitudes. In particular

    V ≥ Σ |d_i| + Q,     Q = Σ_(|d_i|≥2) |d_i|,                        (5)

where d_i are the original coefficients. This follows from j²≥2j at j≥2 and the sum of the squared parts being at least 4j for j≥9.

Suppose the counts are r red and 2r blue. At **every** three-leaf clade in the projected top orient the cherry before the singleton. Let D be the sum of the contributions of these signs to the signed dot product for this split, omitting all other top signs. Then

    D ≥ r − 3Q/2.                                                     (6)

To prove this, start with the root counts (r,2r). At counts (s,2s) with s≥2, the determinant is a multiple of s. Descend to both children if zero, since then they have the same proportions. Otherwise stop, charging at least s to Q. At s=1 keep the triple. Write S for the sum of the s in the stopped regions, not including the kept triples. There are r−S kept triples, and every other three-leaf clade lies inside a stopped region.

For a triple with h red leaves and a singleton having red indicator z, the contribution is h−3z. Among the kept triples this is +1 except for −2 if the singleton is red. Write u for the number of such exceptions. Inside stopped regions a negative term is either −1 using two red leaves or −2 using one. If v terms there are −2, the negative terms sum to at least −S/2−3v/2 since the regions have S red leaves total and triples are disjoint. Thus

    D ≥ r−S−3u−S/2−3v/2 ≥ r−3Q/2,

as Q≥S+2u+2v by disjoint charges to the stopped vertices and the triple roots.

### Lifting the bias through an equal split

Suppose the top has t labels of each of two colors. The first color is to be retained for a projected top, and is in turn split into red and blue by a child split of the attachment. At the parent split compute V as in (5), and write P=V−t≥0. In the original top orient the roots of **all** six-leaf clades made of three cherries, placing the side of two cherries first. Let D₆ be the sum of contributions of just these signs to the child split. If D is the three-leaf sum on the retained projection, then

    D₆ ≥ D − P.                                                       (7)

To prove this, descend the original top from counts (t,t) as long as the two counts are equal and the determinant vanishes, keeping mixed cherries at (1,1) and stopping at nonzero determinants with counts (s,s), s≥2. This partitions the leaves into mixed cherries and stopped clades. For a stopped root write its determinant magnitude as j=sl, l≥1. Its children's two count differences have magnitude l, so their gcds d,e are each at most l. The local excess in the telescoping gcd inequality, using the squared contribution V_j to V, is

    V_j − d − e + s ≥ min(s²,4s) + s − 2.

For j≤8 use s²l²−2l≥s²−2, and otherwise use 4sl−2l≥4s−2. All other local excesses are nonnegative. Their sum together with these stopped excesses is exactly P by telescoping.

After projection a mixed cherry gives one leaf and each stopped clade gives a subtree on s leaves, with all branching above this partition preserved. Away from stopped clades the selected six-leaf signs and the projected triple signs correspond exactly and give the same child contributions. We check the possible loss where a clade touches the partition's stopped parts.

* At s=2 there is at most one projected triple meeting that projected two-leaf clade. Its missing contribution costs at most two. An original selected six-leaf clade touching this stopped part must contain it as the four-leaf child. Its other child is a mixed cherry since every clade above the partition has equal counts, so it gives exactly the projected triple sign. The charge of at least four suffices.
* At s=3 there is at most one projected triple and one selected original clade, each using just the three retained leaves of that region. The possible loss is at most four, covered by a charge of ten.
* At s≥4 both types of clades touching the region lie wholly within it in their respective trees. There are at most s/3 of each, by disjointness. An original selected sign affects at most eight pairs and a projected sign at most two. The loss is at most 10s/3≤5s−2, again covered by the charge.

These cases prove (7).

### Near-minimal means force linear signed contributions

Fix ε>0. Call an attachment inexpensive if its coefficient is below β−ε. At m=3a with a large, every such attachment has one of the two forms above. I claim that for some constant b>0 depending only on ε, at one of its splits the sum of contributions from the proposed three-leaf or six-leaf signs is at least ba. The fair absolute mean of that split is O(√a). The latter follows from (b) and the gcd lower bounds since the whole excess over L(m) is O(√a) and each split's excess over its own gcd bound is nonnegative.

In form 1 use the root. Its mean is at most

    H_(2a) + (β−α−ε+o(1)) √(3a),

by (1) and the two dyadic child bounds. Equations (2) and (5) therefore give V/a bounded strictly below 8/3 for large a. Since Σ |d_i|≥2a, we have Q/a bounded strictly below 2/3. Now (6) gives the claim.

In form 2 take one child split of sizes a/2 and a. Use P for the parent as in (7), and Q for this child as in (5). The parent and this child have absolute means at least

    (g−o(1)) √(3a/2+P),     (g−o(1)) √(a+Q),

respectively, by (2), (5) and the gcd bounds. Relative to 2F(3a/2)+H_(3a/2), we can charge **both** increases over H_(3a/2) and H_a. This uses (1) in the selected child and F in the other. In particular P,Q=O(a) and, putting x=P/a and y=Q/a,

    √(3/2+x)−√(3/2) + √(1+y)−1 ≤ (β−δ) √3/g + o(1).

The constant on the right is below 0.116. If x+3y/2≥1/2, concavity and monotonicity bound the left side below by the smaller endpoint value on the line segment x+3y/2=1/2 in the first quadrant,

    min(√2−√(3/2), √(4/3)−1) > 0.15.

Hence x+3y/2 stays strictly below 1/2 by continuity. Equations (6) and (7) give D₆≥a/2−3Q/2−P, proving the claim in form 2.

### A single law for all attachments of one form

For each form the **original top** alone determines the selected signs and their preferred orientations. We need a small bias to gain on one form while controlling losses on all attachments, even those with much larger fair means.

Use either selection, and independently force each selected sign to its preferred value with probability p, otherwise leaving it fair. All unselected signs remain independent and fair. For an attachment split containing t nonzero selected coefficients, their magnitudes are at most eight. The loss in expected absolute value compared to the fair law is at most

    min(8p√t, 8p²t²) ≤ 8 p^(4/3) t.                                  (8)

For the first bound condition on the set of forced signs. Dropping their constant contribution can only decrease the absolute mean by symmetry of the remaining sum. Average over the set after that drop. By convexity conditional on the original fair signs this gives at least the absolute mean with every selected coefficient multiplied by 1−p. The change is at most p times the original absolute mean of the selected terms, at most 8p√t by their variance. For the second bound, forcing just one sign gives no loss since the other terms are symmetric. If z≥2 terms are forced, the loss is at most 8z by dropping those terms and using the triangle inequality for the original fair mean. Average using z≤z(z−1) at z≥2. The final inequality in (8) follows by separating t at p^(−2/3).

Over all splits of an attachment the sum of t is at most 8m since each selected sign affects at most eight pairs. Thus the expected loss for every attachment is at most 64m p^(4/3). For an inexpensive attachment of the chosen form, omit its designated split when charging losses. That split has new absolute mean at least pba, by taking the absolute value of its signed mean. This gives an extra gain of at least pba−O(√a).

If the inexpensive attachments constitute a fraction at least θ>0, one form accounts for at least θ/2. Choose the corresponding law, with fixed p>0 small enough that 192p^(1/3)<θb/4. Then B/k exceeds the original fair average by at least a positive constant times a for large a. Otherwise the original fair average already gives

    (B/k−L(m))/√m ≥ (1−θ)(β−ε)

for 0<ε<β. These estimates are uniform in k and all trees. Letting θ and ε go to zero proves the lower bound β for J at these sizes.

### A matching mixture

Use the same inflated triples as in (1), but now choose the red member uniformly among **all three** leaves in each triple, independently. The two projected tops are still complete. Independently choose uniform prefix signs inside each of the two attachment children. For any fixed top order the mean optimized score in these children is L(a)+L(2a), since for each column its random signs give the same absolute mean as fair top signs. At the attachment root all contributions above the triples vanish. In each triple the random red position in the fixed order gives a contribution uniform on −2,0,2. These contributions are independent with variance 8/3 each.

Use every outcome with its rational weight, equivalently a finite list of attachments with multiplicities. Every common top order now gives the same total optimized score per attachment,

    L(a)+L(2a) + (g+o(1))√(8a/3),

by (2). This attains β asymptotically by (1). Together with (4) and the exclusion of equal splits outside 3a this proves all the liminf statements.

## Arbitrary matchings at 64

Take a member of family 1 with G≤120. We will show it must have a complete eight by eight grid with one match per cell. On each side contract the eight eight-leaf subtrees, called attachments, to eight tips. The resulting top tree has three upper splits ordering the four 16-leaf clades and four lower splits dividing them. The upper shape is balanced or a comb. Label the clades 0,1,2,3 in a reference order. Write a split as (i,j,k) for intervals [i,j), [j,k). In ancestor-first order these are

    balanced    (0,2,4), (0,1,2), (2,3,4)
    comb        (0,1,4), (1,2,4), (2,3,4).

The left top shape on the four clades is T and the right one U. The seven by seven top part of M is

                right upper    right lower
    left upper       D              Bᵀ
    left lower       A              Z.

Let W be the four by four table of common counts of 16-leaf clades. Each row and column sums to 16. Splitting a row into counts from its two attachments gives two vectors of length four summing to that row. Do this for all rows, and independently for the columns. Call these eight pairs the half margins. They determine A and B, with D already determined by W. Splitting each cell of W into its two-by-two table of attachment intersections then gives Z and all the counts of the eight opposite colors in each attachment.

### A bound for any partition into groups

There is a difficulty if two or more matches share both groups. Interior signs on the two sides can interact, so separate optimization against the tops need not be valid. The following bound for **arbitrary group sizes and top shapes** handles this interaction.

Fix top signs x,y. At a split inside a left group let a,b be count vectors of its children by right group. Against a top split I,J of those colors the coefficient is

    a(I)b(J)−a(J)b(I).

Let s be the dot product against the right top signs, and k=Σ_i a_i b_i. Define s and k symmetrically on the other side. There are exactly k pairs here with their other lowest common ancestor also inside a group. Each such pair contributes a term ±1 times the two interior signs, including multiplicity before cancellation in the determinant.

Independently choose every interior sign with a mean z in [−1,1] of our choice. Each interacting pair contributes at least −(z²+w²)/2 in expectation, where w is its other mean. Summing charges k z²/2 at each vertex. Thus, for any top signs, a lower bound for G is their top-top score plus the sum over all interior vertices of

    V_k(s)=max_{−1≤z≤1} (s z−k z²/2)
          = |s|                      if k=0,
            s²/(2k)                  if k>0 and |s|≤k,
            |s|−k/2                  otherwise.

The optimizing mean for k>0 is s/k clipped to [−1,1]. This argument also works after sampling any joint law of top signs, since it applies conditionally on them.

### Two tables for each top shape

For an attachment with count vector w of length eight we use the following lower bounds on the expected sum of V. Each minimizes over all labeled attachment trees with the given counts.

* F(w) uses all seven opposite signs independent and fair.
* C(w) uses the three upper signs independent and fair, and allows **any fixed four lower signs**, minimizing over them as well.

At a singleton the value is zero. Enumerate every split w=a+b with nonempty parts up to exchanging the children. For F, add the two child values and the mean V_k for the list of seven coefficients above, then minimize. For the second calculation first fix the four signs positive throughout. Add their four signed coefficients into one constant. Since V is even and the other three terms symmetric, this constant may be given an independent fair sign without changing the mean. This yields the same recursion with a list of length four. In either recursion the signs can be shared across vertices because expectations add. It is enough to carry counts, since individual labels of each color can be partitioned according to a,b.

Any other fixed lower signs give the positive-sign problem after interchanging the two colors in the corresponding pairs. This leaves the upper signs unchanged. The program minimizes the second table over those interchanges by storing the smaller count first within each pair and trying every original vector. F is invariant under them. There are 1,086 such fine profile classes. Also make f,c by minimizing F,C for each prescribed vector of four pair sums. There are 165 such vectors. Use the shape of the **opposite** tree for each attachment.

The routine `clip` enumerates signed sums of the nonzero magnitudes. All expectations use the scale 256·lcm(1,…,16), also sufficient for the other calculations. Indeed k≤16 at an eight-leaf split and the tables use at most seven signs. The checker verifies exact divisibility.

### Four sign choices

Let F_L,C_L denote sums for the eight left attachments and F_R,C_R the corresponding right sums. Let h(V) for a matrix V be the sum over its rows of the mean absolute dot product with fair signs. Let p(V) be the maximum sum of absolute entries selected by a permutation for a square matrix. In particular p(0)=0. We use four bounds

    G ≥ F_L + F_R + p(D) + p(Z),                                    (1)
    G ≥ C_L + C_R + h(A) + h(B),                                    (2)
    G ≥ F_L + C_R + h([A Z]),                                       (3)
    G ≥ C_L + F_R + h([B Zᵀ]).                                      (4)

Here brackets join rows horizontally.

For (1), couple each set of opposite signs by a maximizing permutation with the appropriate sign changes. Sample one side uniformly and copy each sign, negated if needed, to its assigned partner. Do this independently on upper and lower parts. Both marginals are uniform, and all top entries outside the two permutations have mean zero contribution.

For (2), sample both upper parts independently and fairly. Optimize each left lower sign against the right upper signs alone, and each right lower sign against the left upper signs alone. Use fresh fair signs at ties. This gives the two h terms. The lower vectors are independent of one another and individually centered, so Z contributes zero in expectation. D does too. Each side's own upper signs are independent of its lower signs, as required for C.

For (3), sample the entire right top and the three upper left signs independently and fairly. Optimize the four lower left signs against the right top. The upper left signs still have zero expected contribution to the top-top score and are independent of their own lower signs. The other choice (4) exchanges sides.

### Excluding coarse counts

Any partial row or column absolute sum in D is at most G. Indeed fix that one sign, optimize against the indicated opposite signs and give all unused signs independent fair values. Likewise the permutation term in (1) can use only the already exposed rows of D, padding by zeros.

For the row w of W belonging to two left attachments with half margins a,b, the contribution to the F sum in (1) is bounded below by f(a)+f(b). The contribution to the C sum and h term in (2) is bounded below by

    c(a)+c(b)+mean absolute dot product for the three determinants of a,b against U.

The transposed statement holds for each column, using T. In `marginal_tables` keep every split w=a+b into two vectors of sum eight, up to exchange. For each of (r,s)=(1,0),(0,1),(1,1),(3,1) keep also the minimum of r times the first charge plus s times the second. For an actual matching, summing these minima over rows and columns, then adding r p(D), gives at most (r+s)G by (1),(2).

The routine `coarse` fills a prefix table P with P[i,j] the total in the first i rows and first j columns of W. The boundary values are fixed. For each pair of upper splits (a,b,c) and (d,e,f), in row-major order of the split lists, we know the total N in [a,c) by [d,f) and the first-child totals X,Y. In fact the boundary indices of a split come from ancestors or the outer boundaries, so the needed entries are already present. Try every integer

    max(0,X+Y−N) ≤ k ≤ min(X,Y)

as the first-child intersection. This fixes P[b,e] and contributes determinant Nk−XY. Any actual table follows one such branch. Apply the row and column caps above as entries become known.

After each completed row of D, the known row endpoints of W are zero, four and the new boundaries from the left splits processed so far. Each column of W has known prefix sums at those endpoints. For each of the four weight choices take the least charge over all columns consistent with these sums. Add the charges for fully known rows of W, ignoring other rows since all charges are nonnegative. Use the partial permutation bound on D. A result above (r+s)·120 excludes the branch. The four choices need not minimize at the same filling.

For each surviving W, `half_margins` recovers all pairs a,b for its rows and columns consistent with the two budgets from (1) and (2), using p(D) but omitting p(Z). It deducts the actual coarse charges and reserves the separate minimum for each remaining row and column. Sorting the two halves just renames the attachments within a clade. Reduce the resulting records by the independent upper tree automorphisms, also exchanging the whole sides for equal shapes. On four tips the comb allows exchanging its last two tips, and the balanced shape permits every permutation preserving the sibling partition.

    T, U                       W      half margins      after symmetry
    comb, comb                 1            9                    4
    comb, balanced             5          287                   60
    balanced, balanced        49         9529                  175

### Testing every finer filling

Within a cell of W of size m with first half counts u,v, the four finer counts in row order are

    k, u−k, v−k, m−u−v+k,

over the same integer range as before with N,X,Y replaced by m,u,v. Group **all** choices of k by the resulting magnitude |mk−uv| in Z. For each row of W and prescribed four magnitudes, try every combination of cell fillings in that row. Store the minima of the two F charges together and of the two C charges together. Likewise do this independently in each column. Relaxing their consistency can only lower the sums. The h and p terms depend only on magnitudes.

The routine `possibilities` applies all four bounds to each candidate matrix of magnitudes, discarding any case forcing G>120. Then, unless both shapes are balanced and all half margins have entries two, it tests the stronger version of (1) using p of the **entire seven by seven top matrix** in place of p(D)+p(Z). Indeed we can couple all seven signs by any signed permutation as in (1). The entries' magnitudes are known from the count data, including Z. The F-table minima for the given magnitudes remain lower bounds, since the two full top marginals are still uniform.

At this cutoff there are 44 additional cases with unbalanced upper shape or nonuniform half margins before applying the seven by seven test. That test excludes them all. The 24,040 remaining cases have balanced upper shapes and all half margin entries equal to two. Thus every cell of W has size four. The finer counts are either four ones or two twos in opposite corners with two zeros. These choices give magnitudes 0 and 4 in Z, respectively. The other top blocks D,A,B vanish.

### A stronger inequality using random matchings

Consider the graph of interior-interior contacts, with an edge for each pair shared between a left and a right attachment. Here each such attachment intersection has just two labels and yields just one edge. Its endpoints are the splits separating that pair on the two sides. No two edges have the same two endpoints, because their attachments identify the cell. An attachment has at most four doubled colors, so the bipartite graph has maximum degree at most four. At each vertex the degree is the earlier k.

Choose a random matching of this graph so that each edge occurs with probability 1/4. To see existence, add dummy vertices to equalize the two sides and dummy edges, allowing parallel edges, until every degree is four. This is possible by pairing unfilled degree slots on the two sides. For any positive regular degree the neighbors of a set must be at least as numerous as the set by counting incident edges. Hall's marriage theorem then gives a perfect matching. Repeated removal partitions the edges into four perfect matchings. Choose one uniformly and discard the dummy edges.

Condition on the top signs as before, and prescribe means z,w in [−1,1] on the two endpoints of an original edge of sign ε. For vertices matched together in the chosen matching, realize their means by independently fixing each sign in the preferred direction with probability equal to the absolute value of its mean. Otherwise use one shared fair sign for the two vertices, multiplying by ε at one end. Thus the expected product is zw+ε(1−|z|)(1−|w|). Different matched pairs and unmatched vertices use independent randomness, always keeping the prescribed means. The endpoints of an unchosen original edge are independent conditional on the matching because the graph of original edges is simple.

Averaging with λ=1/4 gives expected signed contribution at least

    −(z²+w²)/2 + (λ/2) ((1−|z|)²+(1−|w|)²).

Indeed εzw≥−|z||w|, and the difference after this substitution is (1−λ)(|z|−|w|)²/2. Thus we may replace V_k by

    max_{0≤u≤1} |s|u − k u²/2 + k(1−u)²/8.

For |s|≥k this is |s|−k/2, covering k=0. Otherwise it is

    k/8 + max(0,4|s|−k)²/(24k).

This is the `improved` branch of `clip`. It verifies exact divisibility also for these averages.

### Excluding every nonzero bottom matrix

Use the same F,C recursion with the stronger charge. A row of Z with d nonzeros gives two left attachments, each seeing d color pairs of type (0,2) up to order and the others (1,1). Likewise use the columns on the right. The program checks that the two costs depend only on d, trying every choice of these positions and both orders within each pair.

    d          0      1      2        3         4
    F         15/2    7     53/8     115/18    13/2
    C          6     13/2   25/4     115/18    13/2

The remaining bounds use only the matrix and these degree costs. Thus arbitrary row and column permutations, and transposition, preserve the tests whether or not they arise from tree automorphisms. Reducing the remaining supports this way gives 76. The zero matrix already gives the required grid, so set it aside. Apply (1),(3),(4) with the strengthened costs. Just nine supports still need tests sensitive to the signs.

For each of the 1,320 signed possibilities on these supports, first take the four lower signs per side to maximize the Z score and leave all upper signs independent fair. This yields C_L+C_R plus the maximum signed score of Z. In the 312 cases still surviving, couple two **uniform** lower sign vectors more generally. Represent the possible vectors up to simultaneous negation of the four signs on one side by the eight with first sign positive. Pair the two lists by a permutation. Sample a uniform matched pair x,y and negate one vector if necessary for score |xᵀZy|. Then reverse both with probability one half. Both marginals are uniform. The upper signs are independent and fair, so the F bounds apply.

The routine `coupling` maximizes the sum of the eight absolute scores by subset recursion. For a subset of k available partners for the first k entries, try pairing entry k with each one and add the smaller optimum. In every case the average plus F_L+F_R exceeds 120. This finishes the exclusion.

Consequently only Z=0 is possible at G≤120. The 64-leaf tanglegram must be a complete eight by eight grid with one match per cell. The two directional mean bounds sum to 16L(8)=120, so both must be sharp. The general criterion forces complete trees and the stated prefix and uniformity conditions. Indeed a prescribed prefix of length at least three on either side fixes an attachment. The remaining prefix lengths for that attachment and the opposite top add to three. These cover every box at total depth six. The two directional lists of three blocks give the six stated blocks, with transposition on one side.

## Double grids and their forced structure

Take n₀=4 or 8 groups on the left and eight on the right, with two matches per cell. Top against top is zero by uniform cell counts. Between interiors there is one entry of magnitude one from each cell, at the two splits separating its labels. Distinct cells give distinct positions, though one vertex can support several entries.

Call a cell endpoint bad if its separating vertex has any nonzero coefficient against the opposite top tree. A group is free if it has no bad endpoints. For a group with b bad endpoints, we bound below the expected optimized score against independent fair signs on the opposite top, ignoring the interior-interior entries for now. The checker obtains these bounds, given doubled.

    b                0    1    2    3    4    5    6    7    8
    four colors     12   20   16   18   16
    eight colors    30   44   40   42   36   39   38   39   36

### Counting bad endpoints

Within a group the opposite groups are colors. A subtree state (i,j) means i colors occur once and j colors twice. At a split put x singleton colors and y whole double colors into the first child. Let z double colors split between the children and put l=j−y−z. The child states are (x+z,y) and (i−x+z,l).

The opposite top, restricted to the colors present, is an arbitrary binary tree with one leaf per such color. Its leaves carry count vectors according to the two children of this split.

    vector    (1,0)   (2,0)   (0,1)   (0,2)   (1,1)
    count       x       y       i−x     l       z

The routine `lists` tries every tree on this multiset by every nonempty division up to exchange. A single item or a multiset with one coordinate identically zero has no nonzero determinants. Otherwise merge child lists and append the nonzero magnitude, if any, of the determinant of their totals. This covers the actual projection, since omitted colors only cause zero contributions. Take the least mean absolute signed sum of the resulting lists. The top tree may differ from split to split in this relaxation.

At a split the coefficient list is identically zero precisely if the two nonempty child vectors over colors are proportional. Indeed if all determinants vanish then both children of each projected top split inherit the same proportions, down to individual colors. Conversely proportionality makes all these determinants vanish. Thus a zero minimum mean identifies exactly this case since a nonzero coefficient would force a positive mean. Charge zero bad endpoints in this case and z otherwise. Each doubled color separates at exactly one vertex. The recursion `fees` adds this count to the children's bad counts and adds the minimum mean to their costs, minimizing separately at each total count. A singleton costs zero. The two rows of the table are the results at (0,4) and (0,8).

We need an extra case. Say that all separating vertices are tie-free if for **every** opposite top orientation their signed sums are nonzero. In `fees` with `strict=True`, when z>0 we retain only lists with no signing giving zero, testing all their signs. This is necessary for tie-freeness since all opposite top signs can vary independently. The resulting lower bound at (0,8) is **19**.

### Recovering a submatrix of middle signs

Let p,q be the numbers of free groups. Choose independent fair signs on the two tops, and optimize the two interior scores against them. In each free group tie all separating vertices to one sign for that group, which is available because the vertices have zero coefficients against the opposite top. Optimize these new signs for the p by q matrix of cell entries. Every other cell score can be made zero in expectation. Independently on each side, reverse the untied interior signs together with the opposite top signs with probability one half. This preserves both interior scores against the tops. Terms with at least one untied endpoint have mean zero.

Let J(p,q) be the least integer of parity pq at least max(pH_q,qH_p). It lower bounds the signed optimum on that matrix by taking one side fair and optimizing the other, then interchanging roles. The group table gives, with a=2 when n₀=4 and a=3 when n₀=8,

    G ≥ 15 n₀ + 8·2L(n₀) + 3(n₀−p) + a(8−q) + J(p,q).

The first two terms are 108 at 64 and 240 at 128. At 128 only (p,q)=(8,8) survives G≤260. At 64 only (4,8) and (0,8) survive G≤120. These tests simply try every p,q.

Suppose (p,q)=(0,8). The sum of the costs against the tops alone is already at least 4·18+8·6=120. If all left separating vertices are tie-free, the stronger bound of 19 per left group gives a contradiction. Otherwise choose an orientation of the right top giving a tie at some left separating vertex. This event has positive probability. At every occurrence, give that left vertex a fair sign and couple its chosen cell's right endpoint to it to score +1. All right separating vertices are free of any top contribution. Give the other right separating vertices independent fair signs. All other left vertices can use deterministic maximizing signs against the top. Every other middle term has zero expectation because no other edge joins the same two vertices. Outside the tie event, take the right separating signs independent fair and optimize against the tops as usual. This strictly improves 120 in expectation. Therefore (0,8) is impossible.

### Free groups at equality

Now all groups are free. Tying the signs as above gives a four by eight or eight by eight sign matrix. The former contributes at least 8H₄=12. The latter contributes at least 20 by the enumeration below. Thus G≥120 or G≥260, and equality forces the mean cost of every group to meet its lower bound 2L(m) with m the number of opposite colors.

In a free group, start at the root where there are two copies of each color. Until a split separates a repeated color, every split partitions whole colors. The first split on each branch that separates any color has proportional child count vectors, by freeness. Hence it separates every color there into one copy on each side. Such a split must eventually occur along every path since otherwise a leaf would still have doubled colors.

This makes two ordinary attachments with one copy of each color. More explicitly, erase those first separating splits by keeping the first child everywhere to form one attachment, and the second everywhere to form the other. Above these splits the original determinants are four times those for a single attachment, since both child count vectors are doubled. The two attachments together would contribute only twice that single amount. Every such whole-color split has a positive expected absolute contribution by the gcd bound. The original separating splits themselves cost zero. Inside the retained copies the contributions are unchanged. Therefore any split above the first separations would force the original mean strictly above the sum of the two attachment means, already at least 2L(m).

So the root of each group separates all colors. Its two children are full attachments. The three optimizations are now independent, one per top against all opposite attachments and one on the group roots. Equality forces each directional optimum to equal the sum of its means, and forces the middle optimum to be minimal. Apply the general equality criterion. Both trees must be complete, with all corresponding outer blocks using uniform projective column counts. At 64 the four by eight middle matrix also needs uniform counts by the sign-cube test. At 128 the middle condition is exactly orthogonality, as shown next.

These top and attachment conditions give all the prefix boxes. If the two group depths are r and s, the total height is r+s+1. Prescribing prefixes summing to this height fixes a group and its attachment on at least one side. On removing that prefix of length r+1 or s+1, the remaining lengths give the singleton condition for the attachment and the opposite top. Conversely a prefix permutation automatically has two matches in each such group cell and all the claimed block scores when the stated sign tests hold.

## The eight by eight matrix

The signed maximum on an eight by eight sign matrix is at least 20, with equality exactly for orthogonal columns.

For the necessary condition the program enumerates matrices with maximum at most 20. Normalize the first column and first row to all positive by row and column sign changes. This preserves the maximum, and there are 2^15 original choices per normalized matrix since prescribing the first row and first column uniquely undoes normalization.

Represent each column by a seven-bit mask of the negative entries after the first row. For a row-sign mask i, also fixing the first sign positive by reversal, a column j contributes |8−2 wt(i XOR j)|. Append columns in order, beginning with mask zero. A partial score above 20 for any i is impossible.

The seven rows below the first are interchangeable within classes of equal prefixes of the columns already appended. If a class has size t, try each possible number u of new negative entries there, using its u lowest bit positions as representatives. All binom(t,u) choices give isomorphic extensions by permutations preserving previous columns. Multiply the branch weight by this factor and refine the class into its two parts. This accounts for labeled rows exactly, since every prefix has the same number of labeled completions as any permuted copy. There is no division by permutations of columns.

To test the 128 scores simultaneously, each byte starts at 107 plus the score for its mask. In a retained state this is at most 127. Adding one column increases each by at most eight, so there is no carry between bytes. A high bit is set precisely when the new score exceeds 20. The numbers of surviving states from one through eight columns are

    1, 8, 113, 2585, 47677, 684945, 6750, 30.

The weighted total at eight is **151200**. Every final mask list has all eight distinct masks at pairwise distance four, which proves orthogonality.

For sufficiency let x be any sign vector. Its eight dot products with orthogonal columns have squares summing to 64, since the rows are orthogonal as well. The products are even and all congruent modulo four because any two columns differ in four positions. If divisible by four, their absolute sum is at most 16 by bounding each magnitude by its square divided by four. Otherwise all have magnitude at least two and a magnitude above two is at least six. The squares force one six and seven twos, giving sum 20. This occurs by taking a column and changing one bit. This proves the assertion.

## Counting the optimal permutations

For m rows and b columns with u=2^(m−1) dividing b, let

    N(m,b) = 2^b · b! / ((b/u)!)^u.

Choose the ordered sequence of column patterns up to sign with each used b/u times, then choose each column sign. This also counts the choices in a transposed block. In the general dyadic criterion the number of ordered k-tuples of matchings on fixed complete reference trees, when equality is possible, is the product of N(p,km/(2p)) over the indicated powers p.

In our three families the counts for permutations between two fixed complete trees are

    64      [N(1,32) N(2,16) N(4,8)]²
    128     [N(1,64) N(2,32) N(4,16)]² · 2^15 · 151200.

The two families at 64 give the same set of permutations. All choices are independent by the prefix construction. The program prints the expanded integers. We keep the reference leaf positions distinct throughout.

## Supplemental checks and credit

A separate local script rebuilt the signed matrices of all four witnesses by assigning every label pair to its two lowest common ancestors, then optimized the nonzero components independently. It recovered the same component scores in all four cases. It reproduced the three sets of coarse survivors by whole-row enumeration. As a control on the center count, a positive first row and column of an orthogonal matrix force each remaining column to have a triple of positive entries among the last seven rows, with triples intersecting pairwise in one point. Enumerating seven-triple sets and multiplying by 7! gave 151200 again. These controls are separate from the proof.

The agreement formulation builds on [Czabarka, Liu and Székely](https://www.combinatorics.org/ojs/index.php/eljc/article/view/v31i1p57). The digital and grid methods draw on [desk 384](https://github.com/NickPlaysCrypto/left-to-solve-biology/tree/8f6548655029f8d2e504127dc35964ed347ac969/evidence/tanglegram-maximum-crossing-number/NickPlaysCrypto-1), [atlasruntime, desk 2150](https://github.com/atlasruntime/left-to-solve-biology/tree/e174d912b94bdaaa74ca09257821c6b4df3e11a7/evidence/tanglegram-maximum-crossing-number/atlasruntime-1), [PR 184](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/184), [PR 256](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/256) and [my PR 294](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/294). The gcd bound comes from [my desk 2784](https://github.com/woud420/left-to-solve-biology/tree/9f35906cbc4da3766d5cabd94e402d9b30d7e635/evidence/tanglegram-maximum-crossing-number/woud420-13).

Parts of the text and checker are adapted from [my desk 3447](https://github.com/woud420/left-to-solve-biology/tree/63ed7fcf1f9b9228e8f09df524198d128b41be1b/evidence/tanglegram-maximum-crossing-number/woud420-21), which built on [my desk 3347](https://github.com/woud420/left-to-solve-biology/tree/1c1fcb517f596ac5ce67f094f98dd72eac384eeb/evidence/tanglegram-maximum-crossing-number/woud420-20), [my PR 313](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/313) and [ajghergich, PR 305](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/305). The center search adapts the equal-prefix row classes in [my desk 2784](https://github.com/woud420/left-to-solve-biology/tree/9f35906cbc4da3766d5cabd94e402d9b30d7e635/evidence/tanglegram-maximum-crossing-number/woud420-13), now counting weighted extensions with ordered columns. The new arguments include the dyadic equality criterion, the sharp nondyadic coefficients and the bias on three- and six-leaf clades, the correlation gain from the matching of contacts, the full top assignment test at the equality cutoff, the four by eight double grid, the tie-free exclusion and the three extremizer classifications. Developed with OpenAI Codex. Adapted material is shared under [CC BY-SA 4.0](https://creativecommons.org/licenses/by-sa/4.0/).
