# The normalized crossing deficit oscillates

**Certified computation.** An explicit 127-leaf tanglegram has minimum crossing count **3,814**. The checker also proves this is the best possible after deleting one matched pair from any 128-leaf binary prefix matching. Thus γ(127) ≥ 3814. The unrestricted maximum at 127 is left open.

**Separate mathematical theorem.** Put

    Δ(n) = binom(n,2)/2 − γ(n),
    C = (1/2) Σ_{i≥0} c_(2^i) ≈ 1.41234243,
    c₁ = 1,   c_m = binom(m,m/2)/2^m  for even m≥2.

Let ν₂(n) be the exponent of two dividing n. For every sequence n tending to infinity,

    Δ(n)/n → C     if and only if     ν₂(n) → ∞.

In particular Δ(n)/n has **no limit**. Along powers of two it approaches C. Along odd integers its liminf is at least C + 3·10^(−6). Quantitatively,

    Δ(n) ≥ C n + 3·10^(−6) n · 2^(−2ν₂(n)) − O(n^(9/10)),
    Δ(n) ≤ C n + O(n log(2a)/√a)    for every power of two a with a² dividing n.

The constants in the O bounds are absolute. The lower estimate uses a stability argument at an unequal split, the upper estimate uses independent random matchings on a square grid. Both arguments require mathematical review separately from the finite interval.

## Signing identity

For each pair of internal vertices, put A,B,C',D for the child intersection counts in row order, identifying leaves by the matching. The signed matrix has entry

    M_ij = AD−BC'.

This counts agreements minus disagreements for pairs whose two lowest common ancestors are i and j. Flipping either split reverses that contribution, and every pair occurs once. Thus for independent signs on all internal vertices,

    G = max xᵀ M y = binom(n,2) − 2 crt(T).

Consequently Δ(n) is the minimum of G/2 over all tanglegrams of size n.

## The 127-leaf certificate

Run `python3 -I run.py` on Python 3.12. It prints the two trees in Newick format, the matched label pairs and a singleton interval for their minimum. It uses exact integers and finite enumeration throughout.

### Deleting a pair

Label the leaves of two perfect binary trees by seven-bit strings. A binary prefix matching puts exactly one match in every box specified by a left prefix and a right prefix whose lengths sum to seven. Any pair can be brought to labels 0,0 by reference child swaps. This preserves the prefix property since it just permutes the subtrees at each depth.

Start with such a matching and remove 0,0. Suppress the resulting unary vertices. We may keep the old indexing and arbitrary flips at suppressed vertices since those rows and columns are zero. Call the vertices on the former paths to zero distinguished, one at each depth 0 through 6 on either side.

Before deletion, each box at depth sum 6 has two matches in opposite cells, so the block there is a matrix of signs. The block at left depth k has 2^k rows and 2^(6−k) columns. At smaller depth sums all four child counts are equal by subdivision, and at larger sums the box contains at most one match. After deletion the following describes the entire matrix.

* Each depth-sum-6 block has its distinguished corner replaced by zero.
* When k+t<6, the entry for the two distinguished vertices is −2^(5−k−t). Indeed the upper left count, initially 2^(5−k−t) like the other three, lost one.
* All other entries outside those seven blocks vanish.

Choose the distinguished left signs positive and the distinguished right signs negative. This gives 120 from the smaller depth sums, since Σ_{k+t<6} 2^(5−k−t) = 127−7. All remaining choices are independent between the seven blocks.

### Sharp conditional lower bounds

Transpose a block if necessary to put the shorter side of length m on the rows and the longer side of length b=64/m on the columns. Its distinguished first row sign and first column sign have product −1. Negate both sign vectors together if necessary to make the row sign positive. The other b−1 columns can optimize their signs separately. Average over the other m−1 row signs. Each full column contributes the mean absolute sum of m fair signs, since fixing the first sign does not change this mean. The first column contributes zero on average. For m=1,2,4 we obtain 63,31,45/2. The score is odd since there are 63 nonzero entries. Thus the respective conditional maxima are at least 63,31,23.

For m=b=8 the conditional maximum is at least 19. Normalize the seven free rows to have negative first-column entries and the seven free columns to have positive first-row entries, absorbing these changes into the free signs. Let x be the seven-bit mask of negative free row signs and let y denote the mask of negative entries in a free column below the first row. Optimizing the free column signs gives

    7 − 2 wt(x) + Σ_y |8−2 wt(x XOR y)|,

where the sum uses seven masks with multiplicity. The routine `prove_square` excludes an upper bound of 17 for all x. Maintain the 128 scores while appending masks in nondecreasing order. The appended terms are nonnegative, so any score above 17 prunes the branch.

The row symmetry reduction is exhaustive. Among all free row permutations choose the lexicographically least sorted tuple of masks. Rows agreeing on all preceding columns form a group that may be permuted without changing those columns. In the next mask the ones of each group must occupy its lowest bit positions. Otherwise one could reduce this mask while preserving the preceding masks, and re-sorting could only further decrease the tuple. The routine `representatives` tests all possible numbers of ones in each group and `visit` refines the groups after each choice. The numbers of surviving states after 0 through 7 choices are

    1, 8, 79, 1051, 4187, 10689, 4, 0.

As an independent local check, a search without the row symmetry reduction retained 1, 128, 8113, 279552, 1547035, 3320352, 210, 0 states. Thus every deletion in this family has G at least

    120 + 2(63+31+23) + 19 = 373.

### Attainment

The routine `entry` gives the seven sign matrices before deletion. In each short-side-first block the first row is positive. The other first-column entries are negative. In column j>0 the mask below row zero is floor(j/2) restricted to the available bits, except for the central block whose masks are 15, 51, 60, 85, 90, 102, 105 in order. For prefixes i,j of lengths k,t summing to six append to the right prefix the next left bit after i XOR the negative-entry bit at (i,j). Given a left prefix of length k and a right prefix of length 7−k, the last supplied right bit recovers the next left bit, then the previous right bit recovers the next, and so on. This proves the box condition. The program verifies it at every depth and checks that 0 maps to 0.

After removing 0,0 the program constructs M by enumerating all binom(127,2) pairs and locating their two lowest common ancestors using the highest differing bit. It checks every entry against the block description. It then fixes the product of the distinguished signs in each block to −1 or +1, enumerates the other short-side signs and optimizes the free long-side signs. The pairs of conditional maxima are

    (63,63), (31,33), (23,25), (19,21), (23,25), (31,33), (63,63).

Finally it tests all 2^14 distinguished sign choices. For each, add the smaller-depth terms and the corresponding conditional maxima. Dependence only on the distinguished sign product follows by simultaneous sign negation in a block. The largest sum is 373. The program combines the attaining signs, checks their full matrix score and recounts inversions by direct traversal of the two trees. The result is (8001−373)/2 = 3814.

## Unrestricted theorem, lower bound

The mathematical input to this direction is the [woud420-12 argument, desk 2694, revision 6ff856d](https://github.com/woud420/left-to-solve-biology/blob/6ff856d0c12a4df63b891fd092b8f00feaa53e9f/evidence/tanglegram-maximum-crossing-number/woud420-12/README.md). We use its estimates on arbitrary trees, independently of its finite example. The key new issue is to recover a substantial fraction of one column while keeping almost all the contributions from two disjoint rectangles.

### Setup and prior estimates

Take B=⌊n^(4/5)⌋. Internal vertices with at most B leaves below them are small and all others are large. The blocks of each tree are its maximal subtrees of size at most B, including singletons. We can assume G≤4n, since C≤(1/2)Σ_{j≥0} 2^(−j/2)<1.71 by the second moment of a signed sum.

Use these four parts of M,

    A = small left by large right,
    F = transpose of large left by small right,
    D = large left by large right,
    E = small left by small right.

For a row d of A or F let h = E |Σ d_i ξ_i| for independent fair signs. In A, contract each right block to a color. At the given left split let v,w count the colors in its two children. Then d consists of the determinants on the contracted binary tree, formed from the totals of v,w on the two child sets at each vertex. The same applies with sides interchanged for F. We may remove all unused colors and suppress unary vertices, which discards only zero determinants.

Here is the notation of “The potential on a subtree” in desk 2694. Write ‖v‖ for Euclidean norm and |v| for the sum of counts. A vector is pure if it occupies one color. For m=1,2,4,… let Q_m=(m/2)Σ_{i≥0} c_(m 2^i). Interpolate φ linearly between (√m,Q_m/√m) for dyadic m≥2, extending the first line down to argument one. Use

    P(v) = ‖v‖ φ(|v|/‖v‖) + b |v| 1_{v pure},    b=(1−1/√2)/2,
    δ = h − (P(v)+P(w)−P(v+w)).

Formula (5) there gives δ≥0 for every such row. Let H_A,H_F be the sums of h in the two rectangles, with δ_A,δ_F the corresponding sums of δ. Then

    2 C n − J + δ_A + δ_F ≤ H_A + H_F ≤ G,                 (9)

with J≥0 of order O(n^(9/10)). Indeed the potentials telescope inside small subtrees. Each leaf contributes C. At the block roots the sum of the subtracted potentials in both directions is J. Formula (8) of desk 2694 and the bound P(v)≤(√(2/π)/(2−√2)+b)‖v‖ there give the estimate on J, using G≤4n. To see the upper bound, randomize large signs and optimize small signs in each rectangle. Their separate maxima are attainable together since their sign sets are disjoint. Negating the signs on both axes of A preserves these two scores and reverses the sum on D,E. We may thus retain at least the two rectangle maxima.

### Stability of each projected row

Let m be the number of special vertices in the contracted tree. A vertex is special if its two child totals of v+w are one each, one from v and one from w. Its determinant is ±1. Put r = ‖d‖²−m. Call a row regular here if every occupied color has total one and the occupied colors form m such pairs, with no others. Then all determinants other than these m entries vanish. Such a row has zero entries in E (or in its transpose for F), because no two labels of the split lie in one opposite block. In every **other** row we claim

    |d_j| ≤ 16 √(h δ),    h − h_without_j ≤ 200 δ.                (10)

Here h_without_j omits just the coefficient d_j.

We also claim that for **every** row, if the signs are independent with individual means either ε or −ε, 0≤ε≤1, the biased expected absolute sum is at least

    (1−ε²) h − 200 δ.                                      (11)

We first record precisely the gap estimates behind both claims. Write g=√(2/π) and K=(‖v‖+‖w‖−‖v+w‖)/(2−√2). Throughout h²≥(m+r)/2 by the sign bound proved in desk 2694, and |d_j|≤h by averaging first over that sign.

**Pure case.** If v+w is pure then h=0. If both are pure on distinct colors with masses l,k, then h=lk and the potential loss is at most (l+k)/2 by (3) and “Pure inputs” of desk 2694. Unless both masses are one, this gives δ≥h/4. With both one the row is regular.

If only v is pure of mass l, let k be the mass of w outside its color. As in that same section, the sibling counts along the path from the color, times l, give the determinant magnitudes. If k≥5 or a sibling count is at least two, h≥15l/8 and the potential loss is at most (g/(2−√2)+b)l. Otherwise all k≤4 outside colors have one unit each. For k=1,2 we have h=l and the loss is bounded by

    [(1+√2)(1+√2−√3)/2 + b] l < 0.99 l.

For k=3,4 we have h=3l/2 and the loss is bounded by

    [g(3−√5)/(2−√2) + b] l < 1.4 l.

This gives δ≥h/100 throughout, also when only w is pure.

**Both inputs mixed.** By (3) of desk 2694 the potential loss is at most g K. When r≥m, its “Converting variance to the loss in Euclidean norm” gives

    K² ≤ 0.77 (m+r).

Thus if h>0, δ/h ≥ 1−√(4·0.77/π) > 1/200. The case h=0 requires nothing.

If r=0 and m>0, the “remaining equality pattern” there says that besides the special pairs every occupied color has v_i=w_i. If there are any such extra colors, K²≤m²/(m+1). Also h is the mean absolute sum H_m of m fair signs, with H_m≥g√(m−1/2) by (1) there and H_m=H_(m+1) for odd m. For m≥2,

    δ/h ≥ 1 − √(1−(m−1)/(2m²+m−1)) ≥ 1/(10m).

For m=1 use h=1 and K²≤1/2 to get the same bound. Since each entry has magnitude at most one and h²≥m/2, the first part of (10) follows in this case.

It remains to handle 1≤r<m. In fact r=1 is impossible here. Otherwise there is a unique nonspecial vertex z with nonzero determinant, of magnitude one. Contract the special pairs to leaves of color ratio 1/2, where ratio means total v divided by total v+w. At a zero determinant the two child ratios agree with the parent. If any contracted pair lies outside z then z has ratio 1/2 by following the path between them. Its determinant is then a multiple of half its total weight. A unit determinant would make that total two, so z would be special. If all m pairs are below z, each child subtree has constant ratio. Only one child can contain pairs since otherwise both ratios are 1/2. That child with m≥2 pairs has equal v,w counts of at least two each, again impossible for a unit determinant.

For 2≤r<m put e equal to the least even integer ≥m and A₀=m+r/2. The proof of (2) in desk 2694, in the two displays for E f(X) preceding its final squaring step, gives

    h ≥ c_e [A₀+(e−m)/2−r²/(8(e+2))].

That lemma applies with the m special signs and the independent sum from the remaining integer coefficients, of variance r. By (1) there c_e² ≥ g²/(e+3/5). Squaring the positive bracket, keeping the constant and first-order terms around A₀, yields

    h² ≥ g² A₀ [1 + (r/2−r²/(4(e+2))−3/5)/(e+3/5)]
       ≥ g² A₀ [1 + r/(32m)].

Indeed the numerator of the correction is at least r/16. Replace e by r in the subtracted fraction, check r=2 directly, and for r≥3 use r/4+r/(2(r+2))−3/5 ≥ r/16. The denominator is at most 2m. Since K²≤A₀ in this case by the same variance conversion as above,

    δ/h ≥ 1 − 1/√(1+r/(32m)) ≥ r/(70m).

The last step follows by rationalizing and using √(1+r/(32m)) ≤ 33/32. Thus r≤140 h δ. Every entry is at most √r in magnitude, proving the first part of (10) in the last case. In the earlier cases with δ≥h/200 both parts of (10) follow from |d_j|≤h.

### Removing one coefficient

A sum S_l of l≥1 independent fair signs has largest atom at most 1/√l. Indeed for even l that atom is c_l by binomial summation, bounded by g/√l by (1) of desk 2694. For odd l it is c_(l+1). The same atom bound applies after adding any independent integer-valued variable. If the resulting sum Y has a fixed parity, then for any integer a≥0,

    E (a−|Y|)_+ ≤ a²/√l,

because fewer than a units of absolute value allow at most a integers of the given parity.

Omitting an entry of magnitude a loses E (a−|Y|)_+, where Y is the remaining fair signed sum, by averaging over the omitted sign. In the cases 2≤r<m this Y still has at least m−1 of the special signs, and a²≤r. The loss is at most

    r/√(m−1) ≤ 70 √(2m/(m−1)) δ ≤ 200 δ,

using h²≥m/2 and δ/h≥r/(70m). For r=0 with extra colors and m≥2 use a²≤1 and δ/h≥1/(10m) the same way. For m=1 with extras, δ≥h/10 already suffices. This completes (10).

### Biased signs

For δ≥h/200 the right side of (11) is nonpositive. The remaining cases have either only unit nonzero coefficients or m special coefficients and 2≤r<m. Absorb coefficient signs into the sign means.

For m unit coefficients alone, the minimum over the choices of means is attained when the positive and negative means are as evenly split as possible. Indeed, changing one mean from −ε to ε changes the expectation by

    ε E (|Y+1|−|Y−1|),

where Y is the sum of the other signs. The expression inside is odd and nondecreasing. If positive means are at least as numerous as negative among the others, Y stochastically dominates −Y, by pairing opposite means and coupling the remaining signs with their negatives in distribution. Thus the change is nonnegative. Symmetry proves the minimizing claim.

A pair of opposite means sums to ±2 with probability (1−ε²)/4 each and otherwise zero. It therefore has the distribution of the sum of two fair signs kept with probability 1−ε², set to zero otherwise. For odd m the last unpaired sign may be replaced by a fair sign since the sum of the others is symmetric. By convexity it may then also be set to zero with probability ε² for a lower bound. Conditional on the fair signs, average over the independent keep decisions and apply Jensen to the absolute value. This gives at least (1−ε²)H_m and proves (11) for all sums of unit coefficients alone.

With an independent remainder, first keep the largest even number l≤m of special signs. For their biased sum Z and **any** independent finite-valued shift W, we have

    E |Z+W| ≥ (1−ε²) H_l.

To verify this, the integral of (1−cos(tx))/t² over positive t is a fixed positive finite constant times |x| by scaling. The real part of the characteristic function of Z+W is at most the modulus for Z, which by independence is

    [1−(1−ε²) sin² t]^(l/2).

By convexity of the power l/2≥1 this is at most ε²+(1−ε²) cos^l t. The last power is the characteristic function for l fair signs. Integrate the resulting comparison, interchanging the integral and a finite expectation. This proves the bound for every such shift. For the fair signed sum, write X for the independent remainder after the l signs, with variance r+m−l≤r+1. Averaging over the sign of S_l and applying the preceding atom estimate conditional on X gives

    h − H_l = E (|X|−|S_l|)_+ ≤ (r+1)/√l.

Here 2≤r<m and l≥m−1. Thus the error relative to (1−ε²)h is at most

    (r+1)/√l ≤ 105 √(2m/(m−1)) δ ≤ 200 δ.

The final inequality uses m≥3. This proves (11).

### An unequal split forces extra score

Consider a large right vertex j of size s with positive unequal child sizes l,k. The absolute sum of column j in the full matrix is at least

    s − gcd(l,k) ≥ 2s/3.                                        (12)

To see this, color the relevant left leaves by the two children, discard others and suppress unary vertices. At a left split take the gcd of the two color counts in each child, say a,b, and the gcd c for their sum vector. A nonzero determinant is a multiple of ab, hence its magnitude is at least a+b−c. At a zero determinant the vectors are multiples of the same primitive vector so c=a+b. Sum the inequality over all splits. The leaf gcds are one, proving the first bound. Unequal child sizes imply that their gcd divides s with quotient at least three.

Among the small left rows, regular rows contribute at most s/2 to this column's absolute sum. Each nonzero contribution has magnitude one, from exactly two labels below j, one in each left child of the row. The two labels are also in different children of j. No label can be used twice since at a strict left ancestor of such a row the two labels lie together in one child, precluding another such pair with either label. The nonregular rows contribute at most

    Z = 16 √(H_A δ_A)

by (10) and Cauchy–Schwarz. Thus Σ_i |D_ij| ≥ s/6−Z.

Choose all large right signs y independently and fairly. Conditional on y_j, choose the large left signs x independently with means ε y_j sign(D_ij), taking sign(0)=1. Use no other y in making these choices. The expected score on D is ε Σ_i |D_ij|. Optimize each small right sign against its row of F. By (11) this gives at least

    (1−ε²) H_F − 200 δ_F

in expectation. For regular small left rows optimize against all of A. For the other rows omit column j in choosing their signs, taking independent fair signs at ties. The omitted entries have expectation zero and the loss on A from omitting them is at most 200 δ_A by (10). The expected score on E is zero. Indeed the regular rows vanish there, and each other small left sign has mean zero by symmetry of the large right signs except y_j. Those signs of the large right tree are independent of the large left and small right choices. Use independent randomness for all ties.

Adding these estimates gives

    G ≥ H_A+H_F + ε s/6 − ε² H_F − ε Z − 200(δ_A+δ_F).

Let X=G−2 C n+J. By (9), X≥δ_A+δ_F≥0. Now

    ε Z ≤ ε² H_A + 64 δ_A

by the arithmetic-geometric mean inequality. Substitute and use (9) and G≤4n to get

    X ≥ ε s/6 − 4 ε² n − 263(δ_A+δ_F).
    264 X ≥ ε s/6 − 4 ε² n.

Take ε=s/(48n) to obtain s²/(576 n) on the right. Hence

    X ≥ s² / (264·576 n).                                      (13)

Now put t=ν₂(n). If n/2^t>B there must be an unequal split on the right at size at least n/2^t. Indeed follow exact halvings until the first unequal split. After t halvings the size is odd and still greater than B. Apply (13). If n/2^t≤B then n 2^(−2t)≤B²/n≤n^(3/5), already absorbed in the error of (9). Using 1/(2·264·576)>3·10^(−6), we obtain for every tanglegram

    G/2 ≥ C n + 3·10^(−6) n · 2^(−2ν₂(n)) − O(n^(9/10)).

The same bound holds after minimizing, proving the lower estimate.

## Unrestricted theorem, upper bound

Suppose n=a²q for a power of two a. The main point is uniformity in **both** a and q. We use the top groups and full bundles of [desk 2518](https://github.com/woud420/left-to-solve-biology/blob/2553e4850d4fbcd6668f48c57fe8b78b135b2765/evidence/tanglegram-maximum-crossing-number/woud420-9/README.md) with no exceptional corner. For the middle trees we instead take the divisibility construction of [npnelson's PR 291, revision 5f3b35b, Sections 2–5](https://github.com/npnelson/left-to-solve-biology/blob/5f3b35b30e02042d9deea5a81cec11a3ccd8b80a/notes/tanglegram-maximum-crossing-number/npnelson-1.md). We combine the estimates at a cutoff depending on a.

### The grid

Use a top groups in a perfect binary tree on each side. Each group has a middle tree over q bundles. Each bundle has a perfect binary tree with a leaves representing the a opposite groups, once each. In group cell (i,j) we can take **any** matching of the q left bundles with the q right bundles. It tells us how to match their leaves representing those two groups. The order of the group labels within each bundle is also a free choice of the construction.

Top against top gives zero determinants since all cell counts are q. Middle against top is zero since every bundle sees all opposite groups equally. A bottom split against a middle or bottom split sees at most one match. The remaining matrices are the two directions of top against bottom, and middle against middle. We can upper bound the full maximum by adding their separate maxima.

### Top against bottom

Within each bundle use the prefix rule above between its leaves and the opposite group labels, now with log₂ a bits. Any sign matrices at complementary depths are attainable by the same bit recursion, independently between bundles. All other depths give zero. For an opposite top depth with m vertices, concatenate the matching blocks from all bundles. The resulting sign matrix has m rows and b columns with mb=n/2.

By the argument of [PR 294, “The optimum over the whole prefix family”](https://github.com/woud420/left-to-solve-biology/blob/d8512d0c71da065366262bff9bdf219104b0f99b/evidence/tanglegram-maximum-crossing-number/woud420-8/README.md), the sign maximum can be made at most m b c_m + 2 m √b. Indeed independent fair entries give mean m b c_m for fixed row signs after optimizing the column signs. Exposing one entry at a time gives conditional expectation increments bounded in magnitude by one, symmetric about zero. The resulting exponential moment is at most exp(λ² m b/2) after centering, by cosh(z)≤exp(z²/2). The probability of excess 2m√b is at most exp(−2m), so the union bound over 2^m row choices suffices. Summing over m=1,2,…,a/2 in powers of two gives at most

    C n + O(√(a n))

per direction. Here √(an) ≤ n/√a since a²≤n. At a=1 these blocks are empty.

### The middle score

If q=1 there is no middle score. Otherwise take the same padded q-leaf tree of PR 291 in every group, deleting empty branches and suppressing unary vertices after the calculation. At a middle vertex in group i against one in opposite group j, the determinant is just the corresponding single-cell determinant, as only bundles matched in that cell enter the four counts.

For clarity, the precise inputs from Sections 2–5 of the linked note are the following. Use its n=q and put p=⌊log₂ q⌋. Its tree has depth p+2. At depth j the first child size is rounded from half the parent size to the nearest multiple of

    2^min(j, max(0, floor((p−j)/2))),

with ties down. The remaining mass goes to the second child. Within one cell, for a pair of nodes with N common labels and given child margins U,V, round UV/N to adjacent integers with that mean for the upper left child intersection, and fill the others from the margins. Use zero entries for N=0. In increasing order of depth sum these choices use fresh independent randomness and yield a matching. In particular, with X the rounded entry, the determinant NX−UV is conditionally centered with range length at most N, and is zero for N≤1.

At depths d≤e the following two bounds are used for one cell.

1. In Section 4, the estimate for E S immediately after the falling-factorial bound (1) gives E S ≤ 100 q² 2^(−d−e), where S sums N² over pairs at those depths with N≥2.
2. In Section 5, estimate (5) bounds the expected sum of absolute determinants at those depths by 120 q 16^d (3/4)^e whenever e≤p−2(d+1).

The hypotheses apply exactly because every cell uses the prescribed pair of trees with q occupied leaves and the same rounding law. The bounds also hold after exchanging sides.

Now use that law **independently in the a² cells**. For fixed middle depths d≤e consider the whole matrix across the a groups on each side. Let Z be the sum of the cell quantities S. Conditional on previous depth sums the entries are independent and centered, and Z is already fixed. For fixed signs the exponential moment is at most exp(λ² Z/8). Indeed the second derivative of each log moment generating function is a tilted variance, at most a quarter of the squared range by comparison with its midpoint. Integrate twice and use independence.

The full depth pair has at most a(2^d+2^e) sign variables. Taking the exponential of the maximum bounded by the sum of exponentials, then taking logs with Jensen and minimizing over positive λ, bounds its conditional expected maximum by

    √(a(2^d+2^e) log(2) Z / 2).

The bound is trivial if Z=0. The first estimate and Cauchy–Schwarz now give an expected maximum at most

    10 (n/√a) 2^(−d/2).

This gain of √a comes from counting the shared sign variables over all cells. At depths satisfying the second estimate we also have the upper bound 120 n 16^d (3/4)^e simply by adding absolute values.

Use the second bound whenever

    12(d+1)+2 log₂ a ≤ e ≤ p−2(d+1).

The geometric sum over this region is O(n/√a), since 16(3/4)^12<1 and (3/4)^(2 log₂ a)≤1/√a. For each d the other depths e through p+1 number at most 15(d+1)+2 log₂ a. Summing the first bound over these and doubling to include e<d gives O(n log(2a)/√a) for the middle. Some matching attains at most this upper bound. Combining all parts and dividing by two proves the asserted estimate on Δ(n).

### Conclusion

If ν₂(n) tends to infinity, take a=2^floor(ν₂(n)/2). The upper bound divided by n tends to C, and the lower bound gives the same liminf. If ν₂(n) does not tend to infinity, it stays bounded along a subsequence and the lower bound gives a strictly positive gap from C there. This proves the equivalence and the absence of a limit.

## Attribution and scope

The signing and digital construction build on [Czabarka, Liu and Székely](https://www.combinatorics.org/ojs/index.php/eljc/article/view/v31i1p57), [NickPlaysCrypto's desk 384](https://github.com/NickPlaysCrypto/left-to-solve-biology/tree/8f6548655029f8d2e504127dc35964ed347ac969/evidence/tanglegram-maximum-crossing-number/NickPlaysCrypto-1) and [woud420's PR 294](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/294). The restriction by deleting one match, its conditional exclusion and its witness are supplied here. The asymptotic argument uses the specific estimates above from desks 2694 and 2518 and [PR 291](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/291). The finite computation does not require any of the asymptotic results. Developed with OpenAI Codex. The adapted exposition is shared under [CC BY-SA 4.0](https://creativecommons.org/licenses/by-sa/4.0/).
