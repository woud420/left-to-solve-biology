# A sharp 127-leaf grid and new estimates for the unrestricted crossing deficit

The certified interval **[3833,3833]** is the exact crossing minimum of the printed 127-leaf tanglegram. Thus **γ(127) ≥ 3833**, improving 3814 from [desk 2784](https://github.com/woud420/left-to-solve-biology/blob/9f35906cbc4da3766d5cabd94e402d9b30d7e635/evidence/tanglegram-maximum-crossing-number/woud420-13/README.md). This example is optimal in the full grid class defined below. The unrestricted maximum at 127 is open.

Separately, write

    Δ(n) = binom(n,2)/2 − γ(n),    t = ν₂(n),
    C = (1/2) Σ_{i≥0} c_(2^i) ≈ 1.41234243,
    c₁ = 1,     c_m = binom(m,m/2)/2^m  for positive even m.

I obtain the following estimates on unrestricted trees, with absolute implicit constants.

    C + 2^(−t)/8640 − O(n^(−1/10)) ≤ Δ(n)/n ≤ C + O(2^(−t/4)).
    Δ(n)/n ≥ C + 0.00245 − O(n^(−1/10))   for odd n.
    Δ(n)/n ≥ C + 0.01245 − O(n^(−1/10))   for prime n.

In particular the limsup is at least C+0.01245. The general lower correction previously proved in desk 2784 was 0.000003·2^(−2t), and the upper error there was O((1+t)2^(−t/4)). The new lower argument uses conditional centering, simultaneous comparisons with all first unequal splits, and a separate root estimate. The new upper argument removes the logarithmic factor by bounding common counts deterministically in a range of depths. The asymptotic results require mathematical review independently of the finite computation.

Run `python3 -I run.py` with Python 3.12. The output gives the two Newick trees and the matching, then the signed score, counts for the grid exclusion, and the interval. All calculations are exact integers.

## Agreement score

Use matching edges as leaf labels. For one internal split on each side, record the sizes of the four child intersections in a two-by-two table, in reference child orders. Its determinant is agreements minus crossings for pairs with precisely those two lowest common ancestors. Each pair occurs once. A flip of either split reverses its sign. Thus, for M the matrix of determinants and x,y independent sign choices,

    G = max xᵀ M y = binom(n,2) − 2 crt(T).

The minimum of G/2 over size-n tanglegrams is Δ(n). This is the signed method of [Czabarka, Liu and Székely](https://www.combinatorics.org/ojs/index.php/eljc/article/view/v31i1p57).

## A grid with one missing match

Index groups on each side by 0 through 7. Take two matches in each of the 64 group cells except one, which has a single match. In each top tree replace every group by a split with two trees attached, one at each child. Require each attachment to see distinct opposite groups. Thus in each direction fifteen attachments have all eight opposite labels and the other has seven. Allow **every** choice of both top trees, all 32 labeled attachments, the exceptional cell and all cell permutations subject to these rules.

Call the exceptional row and column f and g. Index attachments within each group by 0,1 so that the short one, if present, has index 0. Choose top orders and put

    z = number of rows after f − number before f,
    w = number of columns after g − number before g.

Each is odd between −7 and 7. Write a_i, b_j for the signs between the two attachments in row i and column j respectively, positive if attachment 0 comes first. Let K_ij be +1 if the two attachments match in index order in cell (i,j), −1 in reverse order, and zero at (f,g).

For the chosen row order let P be the maximum signed score summed over the sixteen right attachments compared with that row order. Define Q conversely. Each attachment can be optimized independently. Every pair inside it goes to different opposite groups. These are the only comparisons involving its internal vertices.

For fixed top orders and a,b, the optimized score is

    P + Q − 2 z w − a_f w − b_g z + aᵀ K b.                      (1)

Indeed the full two-per-cell grid gives zero top-top score by diagonal cancellation. Removing the missing match subtracts 2zw from that score. Between the attachments within any row versus the column order, the full grid again gives zero, by exchanging columns. The short attachment removes w units before choosing its sign. The column calculation removes z in the other direction. The only remaining pairs are the two matches inside each full cell.

### Attainment

The program uses top tree U on both sides and f=g=4. It lists attachments in the group order ROWS with index 0 before 1. FIRST is on the right and SECOND on the left. The routine `bit` gives the indicator of an index reversal in each full cell. In the singleton cell index 1 matches index 1. The leaf initially numbered 16i+2j+c is the match from left attachment c in cell (i,j). The program closes the gap left by the missing leaf 72 and matches identical numbers.

Enumerate the 128 orders of each top tree. Given one such order, `closest` minimizes inversions in an attachment recursively. The two possible costs for pairs across a split are complementary and are independent of lower flips. Subtract twice the minimum inversions from the pair count to get its signed score. At fixed z or w the maxima of P and Q are unchanged on reversal. For absolute values 1,3,5,7 respectively the maxima are

    P     147   145   107   105
    Q     149   147   101    99.

For fixed a_f and b_g, enumerate all remaining a and optimize each free b_j by the sign of its column sum. The maximum of aᵀ K b is 20+a_f b_g. Maximizing (1) over the four remaining parameters gives 335. The program combines the attaining layouts, verifies the two leaf permutations and counts the 3833 inversions directly. A separate local check parsed the printed trees, rebuilt all determinants from clade intersections and eliminated the signs again, obtaining 335.

### A central bound for every grid in the class

Fix a_f and b_g arbitrarily. For **any** allowed matrix K we have max aᵀ K b ≥ 19 under these constraints. This uses the seven-column computation of [desk 2784, “Sharp conditional lower bounds”](https://github.com/woud420/left-to-solve-biology/blob/9f35906cbc4da3766d5cabd94e402d9b30d7e635/evidence/tanglegram-maximum-crossing-number/woud420-13/README.md), included here for replay.

Absorb the two prescribed signs into the corresponding row and column. Negate other rows as needed to make the entries in the distinguished column positive and other columns to make the distinguished row positive. These negations amount to reindexing free sign choices. The remaining seven rows and columns give seven column masks y of length seven, each bit marking a negative entry. For the negative free row mask x, optimize the seven free column signs. The score becomes

    7 − 2 wt(x) + Σ_y |8 − 2 wt(x XOR y)|.

It is odd. To exclude maximum at most 17, append masks in nondecreasing order, allowing repeats. Any partial score above 17 rejects a branch since the later terms are nonnegative. Among equivalent row permutations use the lexicographically least sorted list of masks. At each step rows with identical prefixes are interchangeable. The new mask must place its chosen bits at the lowest available positions in each such group. Otherwise permuting just within that group reduces this mask and keeps all earlier masks fixed, giving a smaller sorted list after re-sorting. The recursion in `prove_square` tries every count in every group before refining the groups by the new bit. Its numbers of surviving states are

    1, 8, 79, 1051, 4187, 10689, 4, 0.

### Averaging over top orders in the two directions

Reversing a top order preserves its optimized attachment score, by reversing the attachments. For any two orders put Z=|z| and W=|w|. Take z=Z, w=−W by reversal if necessary, and choose a_f=1, b_g=−1. Now (1) gives

    G ≥ 19 + P + Q + Z + W + 2 Z W.                              (2)

The task is to force the terms after 19 above 314. They sum to an even integer because P and Q are odd (each uses 15·28+21 pairs), and Z,W are odd. Thus this gives G≥335 as required.

For each top tree mark its distinguished group. Up to relabeling the 106 marked shapes suffice. The procedure `shapes` generates unordered unmarked shapes by size with ties resolved by string order. Try every mark. For duplicate detection `layouts` records each orientation using parentheses, stars and one exclamation mark. It reverses if necessary to put the mark in the first half. If two marked trees give the same least string then they are isomorphic by reading that ordered string. Conversely all orientations up to reversal are considered, so isomorphic trees have the same key.

For a fixed marked shape, use the 64 order choices with top root sign fixed. Index the other split signs by bits in postorder, least significant first. For attachment child subsets A,B the signed coefficient against a top split X,Y is

    |A∩X| |B∩Y| − |A∩Y| |B∩X|.

Its contribution after optimizing the attachment split is the absolute signed sum of these coefficients against the top signs. The function `profile` starts with the root coefficient and successively adds and subtracts the others to form all 64 values.

Given any nonnegative weights on top orders, use the following exact subset recursion for the minimum weighted score of one attachment. Single leaves have cost zero. For a set S minimize over splits A,B the sum of the two child minima and the weighted contribution of that split. Numerically larger submask first suffices because exchanging children preserves the absolute sum. This covers all labeled trees. For a top order sampled in proportion to the weights, the expected P is therefore at least fifteen times the full-set minimum plus the minimum omitting the marked group, all divided by the total weight. The directional bound for Q is the same with its own top tree.

The procedure `choices` tries uniform weights conditioned on Z≥k for k=1,3,5,7. It also tries a 3-to-1 mixture of each of the first three such distributions with the distribution at 7, and weights from the explicit table SPECIAL when applicable. These were selected by a search for useful nonnegative weights. Only their checked values matter.

For each pair of top shapes try the two weight lists in all combinations. Couple the induced distributions on Z,W by assigning their masses in increasing order along a common unit interval. The procedure `lower` uses integer lengths at the product of the two denominators. Each step pairs the smaller remaining length and advances each exhausted value. This is a valid joint distribution of orders by sampling within each value according to the conditional weights. The marginal bounds for P and Q still apply. For every one of the 5671 unordered pairs some choice makes the resulting lower bound for the expectation of P+Q+Z+W+2ZW strictly greater than 314. Hence some pair of orders does so. This proves (2) forces G≥335 throughout the class, establishing the restricted optimum.
## Unrestricted estimates, lower bounds

This is independent of the 127-leaf calculation. We use specific potential and block estimates of [desk 2694, revision 6ff856d](https://github.com/woud420/left-to-solve-biology/blob/6ff856d0c12a4df63b891fd092b8f00feaa53e9f/evidence/tanglegram-maximum-crossing-number/woud420-12/README.md). This section states the inputs and proves the refinements needed here. All norms are Euclidean unless indicated otherwise.

### Two rectangles of the sign matrix

We may assume G≤4n, since the claimed lower bounds hold immediately otherwise. Use B=floor(n^(4/5)), and on each side call an internal vertex small when its subtree has at most B labels, large otherwise. The maximal subtrees with at most B labels are the blocks, possibly singletons. Write

    A = small left by large right,
    F = transpose of large left by small right,
    D = large left by large right,
    E = small left by small right

for the four parts of M. In an A row, contract the opposite blocks to leaves called colors. Its entries d_j are determinants against the internal vertices of this color tree. Write v,w for the count vectors by color of the two children of the small left vertex. Thus d_j=v(X)w(Y)−v(Y)w(X) for color sets X,Y at j. Empty colors may be removed and unary vertices suppressed, discarding only zeros. In F interchange sides. A row with all occupied color counts in v+w equal to one has a zero row in E, or in its transpose for F. Indeed no pair in that small split belongs to one opposite block.

Here are the potential estimates we use. Let h=h(d) be the mean absolute sum of d against independent fair signs. For a nonzero nonnegative count vector v write |v| for its coordinate sum. Call the vector pure if it has one occupied color and mixed otherwise. For m=1,2,4,… put Q_m=(m/2)Σ_{i≥0} c_(m 2^i). Let φ interpolate linearly the points (√m,Q_m/√m) for dyadic m≥2, extending the first line down to argument one. The potential is

    P(v)=‖v‖ φ(|v|/‖v‖) + b |v| 1_{v pure},   b=(1−1/√2)/2.

We reuse P for this potential only in the asymptotic argument. Write

    T=v+w,    L=P(v)+P(w)−P(T),    δ=h−L,
    g=√(2/π),    D₀=‖v‖+‖w‖−‖T‖,    K=D₀/(2−√2).

We have h≥‖d‖/√2, δ≥0 and P(v)=C|v| on pure vectors. If T is mixed,

    L ≤ g K + b (total mass of pure children).                    (3)

For at most three occupied colors the first coefficient on D₀ may be taken as (1+√2)/2 in place of g/(2−√2). These are “Sign estimates”, “The potential on a subtree” and formulas (3),(5) of desk 2694. For a sum of l independent fair signs its mean absolute value H_l satisfies H₁=1, H_l=l c_l for even l, and H_l=H_(l+1) for odd l. We also use c_l²≥g²/(l+3/5) for positive even l from (1) there.

By telescoping L over the small subtrees in each rectangle,

    Σ_A L = C n − J_A,        Σ_F L = C n − J_F,                   (4)
    J_A,J_F ≥ 0,             J_A+J_F = O(n^(9/10)).

Indeed the only subtractions left are the potentials of the block roots. The norm sum estimate (8) of desk 2694 applies exactly to these blocks for G≤4n, and P is bounded by a constant times the norm.

### The row estimates to be proved

Call a vertex in the color tree special for this row if the total count in each child is one, one label from v and the other from w. Its determinant is ±1. Write m for the number of such vertices and r for the squared sum of all other determinants. Thus ‖d‖²=m+r. In this section m need not be dyadic.

We need three assertions. First,

    r ≤ 68 h δ.                                                   (5)

Second, set 0≤ε≤3/50 and θ=1−ε². Instead of fair signs take independent signs with means each either ε or −ε. For their signed sum S against d there is a choice of sign σ depending on them, with randomness at ties allowed, such that

    E[σ S] ≥ θ L.                                                (6)

Here E denotes expectation. If T has a repeated color, we can also require E[σ]=0. This centering will remove the entire small-small term when using biased signs.

Third, consider the original root j of the color tree. For a vector x put U(x)=|x|/2 if x has positive total in both root children and zero otherwise. Define u₀=U(T)−U(v)−U(w)≥0. Then

    δ ≥ (3/50) (|d_j|−u₀).                                       (7)

The sharper root bound handles odd and prime sizes.

### Some basic sign comparisons

For a variable S of finite support one can take σ positive above a median, negative below and randomize at equality so E[σ]=0. Then E[σ S]=min_c E|S−c|. For the biased sum above,

    min_c E|S−c| ≥ (1−ε) h.                                      (8)

Indeed, independently at each coordinate keep a fair sign with probability 1−ε, otherwise use the deterministic sign of the bias. Given the keep decisions, the retained fair sum is symmetric, so shifting cannot reduce its absolute mean. Now fix the fair signs and average the retained sum over the keep decisions using convexity. Thus (6) with centering follows whenever δ≥(3/50)h.

For any m unit coefficients, with no centering requirement, E|S|≥θ H_m. Absorb coefficient signs into the means. The minimum occurs at means split as evenly as possible. To see this, changing one mean from −ε to ε changes the expectation by

    ε E[|Y+1|−|Y−1|],

where Y uses the other signs. The expression inside is odd and nondecreasing. If positive means are at least as numerous as negative ones in Y, pair opposite means and couple the remaining positive ones with their reflections to see that Y dominates −Y in distribution. This proves the minimizing claim. A pair with opposite means has the law of a sum of two fair signs kept with probability θ and set to zero otherwise. A final unpaired sign can be made fair without changing the expectation by symmetry of the rest, then also discarded with probability 1−θ for a lower bound. Jensen as in (8) gives the assertion. This comparison also appears in [desk 2784, “Biased signs”](https://github.com/woud420/left-to-solve-biology/blob/9f35906cbc4da3766d5cabd94e402d9b30d7e635/evidence/tanglegram-maximum-crossing-number/woud420-13/README.md).

### A centered sign bound with a remainder

Here is a refinement of the characteristic function argument in desk 2784. Suppose S includes an even number l≥2 of unit coefficients. Let a_i be the remaining integer coefficients and s=Σ a_i². For every real c,

    E|S−c| ≥ θ c_l [ l + s/2 − s(s−1)/(6(l+2)) ].               (9)

Use the positive integration operator I on functions of t>0 with measure proportional to dt/t², normalized by I(1−cos t)=1. The normalizing integral is finite and positive by the behavior at zero and infinity. By scaling, I(1−cos(tx))=|x|. Write v=sin² t in this paragraph. The modulus of the characteristic function of S−c is

    (1−θ v)^(l/2) Π_i √(1−θ sin²(a_i t)).

The real part is bounded above by the modulus. The first factor alone gives a contribution at least θ H_l after taking one minus it and integrating, by convexity of the power l/2 between 1 and cos² t. For the additional contribution multiply one minus the product over i by the first factor, which is at least cos^l t.

Put b_i=sin²(a_i t). Using √(1−x)≤1−x/2 and the first two terms of inclusion-exclusion for a union of independent events gives

    1−Π_i √(1−θ b_i) ≥ (θ/2) Σ b_i − (θ²/4) Σ_{i<j} b_i b_j.

For an integer a,

    a² v − a²(a²−1) v²/3 ≤ sin²(a t) ≤ a² v.

Indeed for a≥1 the ratio sin²(a t)/v is the squared modulus of the sum of exp(2iht) for h=0,…,a−1, with values by continuity. This gives the upper bound directly. For the lower bound expand as a sum over h,k and use cos(2(h−k)t)≥1−2(h−k)²v from the upper bound, then sum the squared differences. The other integers follow by symmetry. It follows that one minus the product is at least

    θ [ s v/2 − s(s−1)v²/6 ],

since the subtracted coefficient after factoring out θ is at most
(Σ a_i⁴−s)/6+(s²−Σ a_i⁴)/8 ≤ s(s−1)/6.
Finally I(cos^l t · v)=H_(l+2)−H_l=c_l, and I(cos^l t · v²)=c_l−c_(l+2)=c_l/(l+2). This proves (9).

### How a nonzero root determinant constrains m and r

If d_j≠0, either the root is itself special or **r≥m**. To see this, contract the special pairs, so that each new leaf has counts (1,1). In any subtree whose two total counts differ, its remaining squared determinants pay at least the number of special pairs below it. Induct from the leaves. For two children with unequal counts in each, simply add their bounds. For a balanced child with counts (a,a) and an unbalanced sibling, the parent determinant has magnitude at least a, and a bounds the number of special pairs in the balanced child. Both children cannot be balanced in the induction step. At a root with nonzero determinant this same argument applies even if the root totals are equal.

### Rows with a pure input

If T is pure, d and L vanish. For two distinct pure inputs of masses p,q we have h=pq and L≤(p+q)/2 by (3) with the smaller coefficient and the norm inequality D₀≤(1−1/√2)(p+q). Unless p=q=1 we have δ≥h/4, implying (5)–(7) by (8), ‖d‖²≤2h² and |d_j|≤h. The two units make one special pair, need no centering and have u₀=1 if d_j≠0.

Suppose only v is pure on color i, of mass p. The nonzero coefficient magnitudes are p times the positive counts of w in the sibling subtrees along the path from i. Let k be their total before the factor p. Thus h≥p H_k, since splitting an integer coefficient into units with independent signs only decreases the mean absolute sum by convexity. If k≥5 or a sibling count is at least two, h≥15p/8 and L≤(g/(2−√2)+b)p<1.52p. Here D₀≤p. These cases have δ≥(3/50)h.

In the remaining cases k≤4, each sibling has count one. By convexity of the norm the ratio D₀/p is bounded by its value at p=1. This value decreases as w_i increases since the derivative of √(x²+k) is increasing. Thus D₀/p≤1+√k−√(k+1). For k=3,4 use (3) and h=3p/2 to get L<1.2p. For k=1 we have w_i≥1 since w is mixed, so D₀/p≤1+√2−√5. Again δ≥(3/50)h.

For k=2, h=p and T uses at most three colors, giving

    L/p ≤ (1+√2)(1+√2−√3)/2 + b < 0.97.

Therefore r≤2h²≤68 h δ. If d_j≠0 its magnitude is p and u₀≥p/2 since v lies in one root child, proving (7). For (6) use (9) with l=2,s=0 after scaling out p. This finishes the pure cases by symmetry.

### Mixed inputs, preliminary estimates

Write T₀=‖T‖, α=⟨v,T⟩/T₀², p=|v|/|T|, R=‖v−αT‖ and u=(2α−1)². We use the following estimates from desk 2694, formula (7) and “Converting variance to the loss in Euclidean norm”. They apply to the color tree with all zero totals removed and both inputs mixed, just as here.

    R² ≤ α(1−α)T₀²,       R² ≥ m(1+u)/2,
    r ≥ 4 [ R²+T₀²(p−α)²−m/2+2m(p−1/2)² ] ≥ 4R²−2m+m u,
    r ≥ 3m u,             K² ≤ F(u) R²,
    F(u) = 4(3/2+√2)/(1+√(1+√(1−u)))².                          (10)

The function F is convex. For use below, F(0)=2, F(1/2)<2.2, F(0.96)<2.66 and F(1)<2.92. When r≤13m/8 and m>0 we have u≤13/24, where F(u)≤2+u/2 by the endpoint chord. It follows that

    K² ≤ (2+u/2)(2m+r−mu)/4 ≤ m+r/2.                            (11)

The linear and quadratic correction terms are nonpositive since r≤2m.

We will also use the fair sign bound from the calculation of (2) in desk 2694. For m≥1 let e be the least even integer ≥m. Then

    h ≥ c_e [ m+r/2+(e−m)/2 − r²/(8(e+2)) ].                    (12)

For clarity, the two polynomial estimates on the binomial sum immediately before the final squaring step there give this bracket for even and odd m respectively. Their derivation uses the fourth moment bound 3r²−2r for the independent integer remainder and holds for arbitrary r≥1. The restriction r≤m there is used only in the subsequent comparison after squaring. We use (12) only when the bracket is positive.

### Mixed inputs with r≥m

We prove δ≥(3/50)h throughout this case. Then (5)–(7) follow from (8), r≤2h² and |d_j|≤h. Zero h is immediate.

First let r≥13m/8. For u≤0.96 we have

    K²/(m+r) ≤ F(u)(29−8u)/84 ≤ 29/42.

The first inequality follows from (10), with the largest ratio at r/m=13/8 if m>0. For the second use the chords F(u)≤2+0.4u up to 1/2 and F(u)≤1.7+u on [1/2,0.96]. The first product is decreasing, and the second is at most (29+8·1.7)²/32 <58 before dividing by 84.

For u>0.96 exchange inputs if needed so that α<0.011. We have T₀²≥100 R². If p≥0.08, then by (10)

    m+r ≥ 4(1+100·0.069²) R²−m > 4.8 R²

for R>0, as m≤2R²/(1+u). If p<0.08 we have a useful strengthening,

    r ≥ 6 [ R²+T₀²(p−α)²−m/2+2m(p−1/2)² ].

Indeed, write ξ(S)=v(S)−pT(S) for each clade. At any split with child totals a,b the increase in the sum of squares from replacing the parent ξ by its two child values x,y is −2xy≤(b x−a y)²/(2ab). The numerator is the squared determinant. This gives coefficient at most 1/6 for ab≥3. At totals 1,1 only special pairs can give positive increase, exactly 1/2−2(p−1/2)² per pair. At totals 1,2 the only possibilities giving positive increase are v counts (1,0),(0,1),(0,2). The ratio to the squared determinant in these cases is respectively p(1−p), 2p(1−2p), p(1−p), all at most 1/6. Summing from the root value zero proves the strengthening. Hence m+r≥6R²−(2−12·0.42²)m≥6R² in this last case. The case R=0 needs no bound. Thus for u>0.96 the ratio K²/(m+r) is at most 2.92/4.8, again below 29/42. In all these cases

    L/h ≤ g K/h ≤ √(4·29/(42π)) < 0.94.

Now suppose m≤r<13m/8. For m≥4 put A₀=m+r/2. Squaring the positive bracket in (12) and retaining its constant and linear terms around A₀ gives

    h² ≥ g² A₀ [1+(r/2−r²/(4(e+2))−3/5)/(e+3/5)].

The fraction is at least 2/15. Indeed bound the numerator from below using e≥m and check the two endpoints r=m and r=13m/8 by concavity. Before subtracting 3/5 the respective lower bounds are

    m/4 + m/(2(m+2)),     39m/256 + 169m/(128(m+2)).

Both after subtraction dominate (2/15)(m+1+3/5) for m≥5, by substitution at five and comparison of slopes. For m=4 use e=4 directly. Since √(15/17)<0.94 this suffices by (11). For m=2 the possible r are 2,3. All coefficients then have magnitude at most one, and h≥H₄=3/2 at r=2, h=H₅=15/8 at r=3. For m=3 the possible r are 3,4. We get h=H₆=15/8 at r=3. At r=4 the remainder consists of four units or a single coefficient of magnitude two, so h≥min(H₇,2)=2. These bounds give the claim by (11).

For m=r=1 contract the special pair. Exactly one nonzero determinant remains, of magnitude one. The special pair must lie below it, since otherwise the ratio v/T at that vertex is 1/2 by following zero determinants to the special pair. Such a determinant is then a multiple of half the vertex total, forcing a second special pair. The child containing the pair has equal counts, so by the unit determinant its totals are (1,1) and it is the contracted pair alone. The other child has totals differing by one. Its descendant ratios are all alike by zero determinants, so coprimality forces a single color. The global proportion p is that of the vertex, between 1/3 and 2/3. If this last color has mass one there must be some further color, since both inputs are mixed. Any such outside color has the same proportion p, and mass at least three. If the last color has mass greater than one its mass is already at least three. Thus T₀²≥11. The tangent bound for the square root applied to ‖pT+(v−pT)‖ and ‖(1−p)T−(v−pT)‖ gives

    D₀ ≤ ‖v−pT‖²/(2p(1−p)T₀) ≤ (3/4)/(2p(1−p)√11).

The numerator bound follows from (10). With h=1, (3) suffices.

### Mixed inputs with r<m

The root coefficient vanishes in this case by the special-pair count, so (7) holds. If r=0, the nonzero coefficients are m units and (5) is automatic. For no repeated colors the uncentered comparison suffices for (6). With repeated colors the “remaining equality pattern” calculation of desk 2694 gives K²≤m²/(m+1). For m=1 use (8) and L≤g/√2. For m even apply (9) with l=m. For odd m≥3 apply it with l=m−1,s=1, using

    (l+1/2)²/(l+3/5) ≥ l+2/5 ≥ m²/(m+1).

In the remaining case we have 2≤r<m. In fact r=1 would leave one unit determinant after contracting the pairs. A pair outside it again forces ratio 1/2 there and another special pair. With all m pairs below it they must be in one child since that child's ratio is 1/2 and the determinant is nonzero. The determinant is then divisible by a count at least m≥2.

For (5) use the same squaring of (12) as above. Here

    r/2−r²/(4(e+2))−3/5 ≥ r/10.

For r=2 use e≥3. For r≥3 use e≥r+1 to bound the left side by at least r/4+3r/(4(r+3))−3/5. Since e+3/5≤1.6m, we have h²≥g²(m+r/2)(1+r/(16m)). By (11) and rationalizing 1−1/√(1+x) at x≤1/16, we get δ≥h r/(34m). As h²≥m/2, this proves (5).

For (6) take l the largest even integer at most m and s=r+m−l. By (9) the centered comparison follows from (11) and c_l²≥g²/(l+3/5) if

    r/2 − s(s−1)/(3(l+2)) ≥ 3/5.

Indeed this makes the bracket in (9) at least the arithmetic mean of l+3/5 and m+r/2. For r≥3 use s≤r+1, l≥r, giving at least r/6+r/(3(r+2))≥7/10. For r=2 with l≥4 the bound is at least 2/3. For m=3,r=2 the bracket times c₂ is 13/8, larger than 2g as required. This finishes all three row estimates.

### Correlating the large signs

Choose large right signs y independently and fairly. Conditional on y choose the large left signs x independently with means either ε or −ε. Optimize each small left sign against A using y only, with deterministic tie resolution. The expected score on A is H_A=Σ_A h. For each small right sign use (6) conditional on y. This gives at least θ(Cn−J_F) in expectation on F. The score on E has expectation zero because each small right sign with a nonzero column there has conditional mean zero. Thus

    G ≥ (2−ε²) C n − J_A−J_F + δ_A + E[xᵀ D y],                (13)

where δ_A=Σ_A δ. A potential drop can be negative, which is harmless in (6) and in this sum.

For the right root j take the means ε y_j sign(D_ij) with sign(0)=1. This gives E[xᵀ D y]=ε Σ_i |D_ij|. In the **full** column, if the root child sizes have gcd d, the absolute sum is at least n−d. Indeed color left leaves by the two right children. At a left split let a,b be the gcds of the two child count vectors and c that of their sum. A nonzero determinant has magnitude at least ab≥a+b−c. For a zero determinant the vectors are multiples of the same primitive vector and c=a+b. Sum from leaf gcds one. This argument from desk 2784 works also for a nonroot column after restricting to the labels below it.

Summed over small left vertices, u₀ in (7) telescopes to at most n/2 since U is zero at leaves. Thus at ε=3/50,

    δ_A + ε Σ_i |D_ij| ≥ ε(n/2−d).

For odd n the proper divisor d is at most n/3, and for prime n it is one. By (13) the lower corrections to Δ(n)/n are therefore at least

    ε/12−ε² C/2     and     ε/4−ε² C/2,

respectively, up to O(n^(−1/10)). Since C<1.413 this proves the stated constants.

### The dependence on t

If n/2^t≤B the claimed extra term is absorbed by the error. Otherwise descend from the right root, stopping at the first unequal split on each path. Every unstopped path reaching depth t has an odd total n/2^t>1 there. Thus the stopped vertices J partition the labels, have size greater than B, and k=|J|≤2^t.

For j in J of size s, the full column has absolute sum at least 2s/3 by the gcd bound. Special entries in that column sum in magnitude to at most s/2 over small left rows. Each uses two labels below j in different children of that row. A strict left ancestor already has both in the same child, so no label can be used twice in this way. By (5) and Cauchy–Schwarz the remaining small entries across J sum in magnitude to at most √(68k H_A δ_A). Therefore

    Σ_i Σ_{j∈J} |D_ij| ≥ n/6 − √(68k H_A δ_A),

where i ranges over all large left vertices. Use means ε times the sign of Σ_{j∈J}D_ij y_j. Independence kills the other columns, and the fair sign bound gives

    E[xᵀ D y] ≥ ε n/(6√(2k)) − ε √(34 H_A δ_A).

Indeed on k entries the Euclidean norm is at least the absolute sum divided by √k. By (4) we have H_A≤Cn+δ_A. For ε≤1/100, completing the square gives

    δ_A − ε √(34 H_A δ_A)
      ≥ (1−ε√34) δ_A − ε √(34 C n δ_A)
      ≥ −34 C n ε²/(4(1−ε√34)).

Using C<1.413, the total quadratic loss in (13) is less than 15 n ε² for positive ε in this range. Take ε=1/(180√(2k)). Dividing by two gives the claimed lower correction 1/(8640k) ≥ 2^(−t)/8640, up to O(n^(−1/10)).
## Unrestricted estimates, upper bound

We prove a uniform estimate for n=a² q, where a is any power of two and q is any positive integer,

    Δ(n) ≤ C n + O(n/√a).                                        (14)

This gives the claimed result by taking a=2^floor(t/2). The construction uses the same groups as the upper bound in desk 2784. We give details to identify the dependencies and isolate the improvement at unequal depths.

### Groups and full bundles

Use a groups on either side in perfect top trees. In every group take a middle tree over q bundles. Each bundle is a perfect tree with a leaves, one per opposite group label. In each group cell one may match the q relevant left leaves and q relevant right leaves by an arbitrary permutation. This freedom is independent of the order of opposite labels inside each bundle.

Top against top gives zero since all cell counts agree. Middle against top gives zero since every bundle has the same proportions. A split inside a bundle sees only one match to any single opposite group. The remaining parts are top against bundle interiors in both directions and middle against middle. Adding their separate maxima gives an upper bound.

For the first two parts use [PR 294, “The optimum over the whole prefix family”](https://github.com/woud420/left-to-solve-biology/blob/d8512d0c71da065366262bff9bdf219104b0f99b/evidence/tanglegram-maximum-crossing-number/woud420-8/README.md). For clarity put h=log₂ a and label opposite groups by h-bit strings. In each bundle assign a group label x to a position y by writing y from left to right. For k=h−1,…,0 append bit k+1 of x numbered from the left, XOR an arbitrary bit indexed by its first k bits and the current h−1−k bits of y. Given k initial bits of x and h−k of y one recovers the rest of x backwards. Thus all prefix boxes at depth sum h have one match. At depth sum h−1 there are two, in opposite corners chosen by the table bit. Smaller depth sums give equal counts in all four child boxes, and larger sums have at most one match.

For a top depth with m rows, concatenate the matching blocks from all bundles. The matrix has b columns, mb=n/2, and signs freely selectable. As proved in PR 294, choose entries to make the maximum at most mb c_m+2m√b. Indeed independent fair entries give for fixed row signs and optimized column signs mean b H_m. Exposing each entry gives a conditional expectation increment of range length at most two. The centered exponential moment is bounded by exp(λ² mb/2) using cosh u≤exp(u²/2) for these conditionally symmetric increments. The probability of excess 2m√b is at most exp(−2m), so a union bound over row signs suffices. Sum over m=1,2,…,a/2 in powers of two. This gives Cn+O(√(an)) per direction. The blocks are empty at a=1. Since a²≤n, the error is O(n/√a).

### The middle matching

When q=1 nothing remains. Otherwise apply the construction of [npnelson, PR 291, revision 5f3b35b, Sections 2–5](https://github.com/npnelson/left-to-solve-biology/blob/5f3b35b30e02042d9deea5a81cec11a3ccd8b80a/notes/tanglegram-maximum-crossing-number/npnelson-1.md) with its size parameter equal to q. In each group use its padded tree of height p+2 with p=floor(log₂ q). At depth j the first child gets the nearest multiple of

    2^min(j, max(0, floor((p−j)/2)))

to half the size, ties down. The other gets the remainder. For each cell separately initialize common counts N_uv with the prescribed sizes when either index is a root. At each pair of splits with common count N and first-child margins U,V, round UV/N to adjacent integers with that mean to obtain the first child intersection X. Fill the others from the margins. Use zeros for N=0. Process by increasing depth sum with fresh independent randomness, including independence between cells. This yields consistent integer tables and hence a matching in each cell, deleting empty branches and suppressing unary vertices. At this split pair the middle determinant is exactly NX−UV from that cell. Conditional on previous depth sums it is centered with range length at most N. Terms for a given pair of depths are conditionally independent.

Here are the inputs from the linked proof with these identical trees and rounding law.

* Section 2 bounds each depth-j size by 5q·2^(−j). For j≤p, the deviation from q·2^(−j) is at most 2.415·2^((p−j)/2).
* At depths d≤e, Section 4 just after (1) bounds the expected sum of N² over N≥2 in one cell by 100 q²·2^(−d−e).
* At d≤e≤p−2(d+1), Section 5, formula (5), bounds the expected sum of absolute determinants in one cell by 120 q · 16^d (3/4)^e.

All apply with the sides interchanged. These estimates concern the law of one cell. No independence between depths is required.

### A deterministic count bound

For d≤e≤p−2(d+1), every realization has

    N_uv = O(q·2^(−d−e))                                        (15)

at these depths. Here is the argument. Fix a right edge v to child w and let β=|w|/|v| for node sizes in the padded tree, assuming |v|>0. For a left node u at depth d,

    |N_uw − β N_uv| ≤ d.

This holds at the root with equality zero. Descending one left edge, the difference is the previous difference times the fraction of the old N_uv passing to that child, plus a rounding error at most one in magnitude. If N_uv=0 all descendant counts are zero. This proves the bound by induction.

For a right node v of positive size apply this along its path with u now fixed. The ratios telescope and give

    |N_uv − |u| |v|/q| ≤ d Σ_{w on path after root through v} |v|/|w|.

The sum is O(1). For a path node at depth j≤p−6, the deviation estimate implies |w|≥q·2^(−j)/2. The ratio is then at most 10·2^(j−e). For the bounded number of later depths it is at most one. This proves N_uv=O(q·2^(−d−e)+d). In the stated range q·2^(−d−e)≥2^(d+2), proving (15). Zero-size nodes are immediate.

### Using the smaller variance between comparable and widely separated depths

Fix middle depths d≤e. Let Z sum N² for N≥2 across all a² cells. For any fixed signs the determinant sum, conditional on previous depth sums, has exponential moment at most exp(λ² Z/8). Indeed the second derivative of each log moment generating function is a tilted variance, at most one quarter of the squared range. Integrate twice and use independence. Counts below two give zero. There are at most exp(H) choices with H=a(2^d+2^e) log 2 since all cells in a row or column share the corresponding group signs.

Bounding the exponential of the maximum by the sum over choices, using Jensen and optimizing λ gives conditional expected maximum O(√(H Z)). The second input above thus gives the unconditional bound

    O(a^(3/2) q · 2^(−d/2)).                                      (16)

When e<12(d+1) or e>p−2(d+1), use (16). There are O(d+1) such depths e≤p+1 for each d. The sum is O(a^(3/2)q).

Now let 12(d+1)≤e≤p−2(d+1). Let L₀ be an absolute constant times q·2^(−d−e) as in (15), bounding all absolute determinants. Conditional on earlier depth sums let V be the sum of the conditional second moments of the entries. The third input and |D_ij|²≤L₀ |D_ij| for the middle entries give

    E V = O(L₀ a² q · 16^d (3/4)^e).

For λ in (0,1/L₀], a fixed signed sum has conditional exponential moment at most exp(λ² V) by exp(x)≤1+x+x² for |x|≤1. The conditional expected maximum is at most H/λ+λ V. Taking λ=min(√(H/V),1/L₀), with the second choice at V=0, and then taking expectations gives

    O(√(H E V)+L₀ H)
      = O(a^(3/2) q · 2^(−d/2) √(16^d (3/4)^e) + a q · 2^(−d)).   (17)

Use (17) until e reaches 12(d+1)+2 log₂ a. The first term sums geometrically to O(a^(3/2) q) since 16(3/4)^12<1. The second term appears O(1+log a) times per d and sums to O(a q (1+log a)), again O(a^(3/2)q). Beyond this threshold within the stated range use the third input directly, summing expected absolute values over all cells. The geometric sum is O(a² q/√a) since (3/4)^(2 log₂ a)≤1/√a.

Include the reflected depths as well. Some matching attains at most this total expected bound O(a^(3/2)q)=O(n/√a) for the middle. Adding the two top contributions and dividing by two proves (14).

## Attribution and scope

The grid idea builds on [TheBeems, PR 184](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/184), [atlasruntime's desk 2150](https://github.com/atlasruntime/left-to-solve-biology/blob/e174d912b94bdaaa74ca09257821c6b4df3e11a7/evidence/tanglegram-maximum-crossing-number/atlasruntime-1/README.md) and [mv2sa's desk 2546](https://github.com/mv2sa/left-to-solve-biology/blob/f952f3e3071a3c118628932235c84485a5745b1d/evidence/tanglegram-maximum-crossing-number/mv2sa-2/README.md). Weighted profile minimization develops [desk 3041](https://github.com/woud420/left-to-solve-biology/blob/7ffc794abd7de0a1d4b7e815b69508331425dec0/evidence/tanglegram-maximum-crossing-number/woud420-14/README.md). The central masks and seven-column exclusion reuse my desk 2784. The new witness changes the top shapes and attachment lists, and the exclusion over marked shapes uses coupled distributions and weighted split minima. The two directions of the asymptotic argument use the specific prior estimates from desks 2694 and 2784, PR 291 and PR 294 linked above. The prefix construction and bundle method build on [NickPlaysCrypto's desk 384](https://github.com/NickPlaysCrypto/left-to-solve-biology/tree/8f6548655029f8d2e504127dc35964ed347ac969/evidence/tanglegram-maximum-crossing-number/NickPlaysCrypto-1) and [desk 2518](https://github.com/woud420/left-to-solve-biology/blob/2553e4850d4fbcd6668f48c57fe8b78b135b2765/evidence/tanglegram-maximum-crossing-number/woud420-9/README.md). Developed with OpenAI Codex. The adapted exposition is shared under [CC BY-SA 4.0](https://creativecommons.org/licenses/by-sa/4.0/).
