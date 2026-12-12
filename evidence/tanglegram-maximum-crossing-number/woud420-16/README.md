# A sharp 255-leaf grid and matching powers in the crossing deficit

The certified interval **[15837,15837]** is the crossing minimum of the printed 255-leaf tanglegram. Thus **γ(255) ≥ 15837**. The example attains the maximum within the grid family defined below. The unrestricted maximum at 255 remains open.

Separately, for the unrestricted maximum γ(n), put Δ(n)=binom(n,2)/2−γ(n) and t=ν₂(n). The second part proves that for absolute constants c>0 and A<∞,

    C + c · 2^(−t/4) − A n^(−1/10) ≤ Δ(n)/n ≤ C + O(2^(−t/4)),
    C = (1/2) Σ_{i≥0} c_(2^i) ≈ 1.41234243,
    c₁ = 1,    c_m = binom(m,m/2)/2^m  for positive even m.

The new lower estimate matches the power in the upper estimate from [desk 3071](https://github.com/woud420/left-to-solve-biology/blob/2cbce0a37ad85e6f9ff45c29c6e696a3c49bfe28/evidence/tanglegram-maximum-crossing-number/woud420-15/README.md). In particular Δ(n)/n−C has order 2^(−t/4) whenever 2^t=o(n^(2/5)). This asymptotic proof requires separate mathematical review.

Run `python3 -I run.py` with Python 3.12. The program prints both Newick trees and the identity matching, the signed optimum and inversion check, counts from the restricted optimality proof, and the interval. All certificate calculations are exact integers.

## Agreement score

Label the leaves by matching edges. For an internal vertex on each side, form a two-by-two table of child intersection sizes using fixed reference orders. Its determinant counts agreements minus crossings for pairs having precisely those lowest common ancestors. A flip at either vertex negates this score, independently of every other flip. Each pair occurs once. Thus, writing M for the determinant matrix and x,y for the two sign vectors,

    G = max xᵀ M y = binom(n,2) − 2 crt(T).

The minimum of G/2 over size-n tanglegrams is Δ(n). This uses the sign representation of [Czabarka, Liu and Székely](https://www.combinatorics.org/ojs/index.php/eljc/article/view/v31i1p57).

## The four-attachment grid

Use any top tree on eight groups on each side. Replace group i by a split with two subgroups p=0,1. Each subgroup has two trees attached, indexed by c=0,1. Require each attachment to see every opposite group exactly once, with one exception on each side. There is one distinguished cell (f,g) with only three matches. In its row and column the attachment (0,0) omits the opposite distinguished group. Allow arbitrary labeled trees in every attachment.

In each of the 63 full cells require one match between each pair of subgroups. Subject to this, allow arbitrary permutations of the four matches. In the distinguished cell allow **any** bijection of the three available attachments, including the possibility of two matches between the two subgroups indexed 1. As shown below, our witness beats every example with distinct subgroup pairs throughout by at least one crossing.

### Witness and exact evaluation

The checker uses the top U on each side with f=g=4. It lists the right and left attachments as FIRST and SECOND in group order ROWS, then in lexicographic (p,c) order. Their leaf labels indicate opposite groups. In a full cell (i,j), map a left attachment (p,c) to a right attachment (q,d) by

    q = c XOR switch(j,i,p),      d = p XOR switch(i,j,q).

This is invertible by reversing the operations. In the distinguished cell use identical attachment indices on both sides. The left match label 32i+4j+2p+c is decreased by one above the omitted label 144.

For the exact score the checker works on the two resulting trees directly. It checks the two disjoint-union recursions for label sets and builds all determinants, obtaining 1308 nonzero entries. Number the 508 internal vertices in postorder on the left then on the right. A bit zero means no flip. Store each nonzero determinant d as the table (d,−d,−d,d) on its two variables, with scope positions indexing successive bits from the least significant.

At every elimination step, select a remaining variable with the fewest neighbors among the current table scopes. For each assignment to its neighbors sum all its incident tables with the variable set first to zero then to one. Replace those tables by the pointwise maximum and retain the optimizing bit. This is exact because no other term uses that variable. A constant goes directly into the total. No elimination has more than ten neighbors. Reversing the steps yields an attaining assignment. The result G=711 gives (32385−711)/2=15837. The checker traverses the flipped trees and counts these inversions directly. I also checked the score locally by enumerating the top orders and optimizing the internal attachments separately as in the decomposition below.

### A lower bound on the signed score throughout the grid family

For fixed top orders put z equal to the number of rows after f minus the number before it and define w analogously at g. Write Z=|z|, W=|w|. Let P be the maximum signed score of all right attachments compared to the top row order and Q the analogous score of left attachments against the column order. The attachments are independent because pairs inside each go to different opposite groups. Their optimized scores are unchanged by reversing an entire top order. Choose reversals giving z=Z and w=−W.

Use signs a_i and b_j for the subgroup orders in row i and column j and x_ip, y_jq for the two-attachment orders inside subgroups. A positive sign puts index 0 first. Set

    a_f=1,    b_g=−1,    x_f0=1,    y_g0=−1.

The top-top comparisons contribute −4zw. Indeed the uniform four-per-cell counts give zero and the missing match removes 4zw. Comparisons between subgroups in the same row versus different columns give −2a_f w, and those between attachments in the same subgroup versus different columns give −x_f0 w. In each case the two sides of the split have identical group counts before deletion, respectively two or one per column. The opposite comparisons give −2b_g z and −y_g0 z. Together with the internal attachment scores this accounts for every pair outside a single cell. The subtotal is

    P + Q + 4 Z W + 3 Z + 3 W.

It remains to show that the within-cell pairs can contribute at least 69 in total. In a full cell the pairs in different subgroups on both sides cancel. Each pair in one right subgroup compares the order of its two attachments with the order of the two left subgroups. This gives a term ±a_i y_jq for each q. Conversely there is a term ±b_j x_ip for each p. Thus these terms separate into two directions.

The distinguished cell has just two possible subgroup count tables

    [0 1]      [1 0]
    [1 1]  or  [0 2].

In the first case it contributes −a_f b_g=1 plus terms ±a_f y_g1 and ±b_g x_f1. In the second it contributes 2a_f b_g=−2 plus ±x_f1 y_g1. We lower bound the two directional maxima separately, charging at worst −1 for this last interaction.

### Two short sign estimates

Consider the direction with the seven free a_i, denoted by the vector u of signs. The fixed y_g0 gives a linear form L(u) with seven unit coefficients up to signs. Maximizing each free y_jq independently gives an absolute value. There are fourteen terms of the form |1+v·u| from j≠g, with arbitrary seven-sign vectors v after absorbing signs. The free y_g1 gives a fifteenth such term for the first distinguished table, or |v·u| for the second. The opposite direction is identical after sign changes.

Here is a useful obstruction. For any fifteen sign vectors v, the sum

    F(u) = Σ_v |v·u|

has mean 15 H₇=525/16 over uniform u, since the mean absolute sum H₇ of seven fair signs is 35/16. Its coefficient E[F(u) u₁u₂] has magnitude at least 5/16. Indeed each summand contributes (5/16)v₁v₂. Conditioning on the other five signs gives the factor 1/2 when their signed sum has magnitude one and zero otherwise, averaging to 5/16. An odd number of such contributions cannot cancel. If F≤33 everywhere, the nonnegative function 33−F would have mean 3/16, too small to support this coefficient. Hence max F≥35 by odd parity.

For either type of directional score, the even part under u↦−u is F because v·u is odd. The odd part equals L(u) plus one sign per full term, namely sign(v·u). For fifteen full terms we obtain a maximum at least 35. For fourteen full terms and one short term, the odd part is an odd integer, so the maximum is at least 36. These bounds also hold in the reflected direction. Consequently the first distinguished table pays at least 1+35+35=71. The second pays at least −2−1+36+36=69. We have proved

    G ≥ 69 + P + Q + 3(Z+W) + 4 Z W.                             (*)

### Coupled top orders

We show that for some orders the expression after 69 in (*) exceeds 640. It is even because P,Q each use 31·28+21 pairs and Z,W are odd. Thus G≥711 as required.

The computation adapts the marked-shape and weighted split recursion of desk 3071 with new weights and payoffs. Enumerate every unordered top shape using lexicographic order to break ties of child size, then mark any one group. For deduplication enumerate the oriented strings with parentheses around each internal vertex, a star for each ordinary leaf and an exclamation mark for the distinguished one. A top root order may be fixed since simultaneous reversal preserves the score, and we orient the string by reversal to put the mark in the first half. Equal least strings give isomorphic marked trees, and isomorphic marked trees give equal least strings. There are 106 representatives.

For a given marked top tree use all 64 choices of its nonroot signs, indexed by bits in postorder. For any split A,B of an attachment and any top split X,Y the coefficient is

    |A∩X| |B∩Y| − |A∩Y| |B∩X|.

The function `profile` computes the 64 absolute signed sums of these coefficients by repeated addition and subtraction. These are the best scores for that split alone. Given nonnegative weights on the top choices, the minimum weighted score of one attachment on S follows by a subset recursion. Singletons cost zero. Otherwise minimize over unordered partitions A,B of S the sum of the child minima plus the weighted split score. This includes every labeled attachment. Hence the mean of P is at least 31 times the minimum full cost plus the cost omitting the mark, all divided by the total weight. The same holds for Q with its own top shape.

For each marked shape, `choices` uses uniform weights restricted to Z≥k for k=1,3,5,7 and also three-to-one mixtures of each of the first three with the distribution at seven. The table SPECIAL supplies more nonnegative weights indexed by the marked strings. These weights were sought by optimizing the weighted lower bounds. Only the integer tests of the supplied weights are needed.

For each pair of marked shapes and each candidate pair of weights, couple Z,W by laying out their masses in increasing order on the same interval. The routine `lower` uses integer lengths with denominator the product of total weights. It pairs the smaller remaining length and advances each exhausted value. This gives a joint law of top orders by sampling conditionally within each value with the prescribed marginal weights. The two mean attachment bounds still apply, and the joint law gives the mean interaction 3(Z+W)+4ZW. For each of the 5671 unordered pairs some weights give a strict lower bound above 640. Hence some pair of orders does too. This proves the restricted optimum independently of any asymptotic estimates. In the first distinguished case the stronger within-cell bound gives G≥713, so at most 15836 crossings after minimization.
## The dyadic rate for unrestricted trees

We prove the following lower bound with absolute constants c>0 and A<∞, using the notation of the agreement score above. Put t=ν₂(n), the exponent of two dividing n, and

    C = (1/2) Σ_{a≥0} c_(2^a) = 1.41234242…,
    c₁ = 1,    c_m = binom(m,m/2)/2^m  for positive even m.

Then

    Δ(n)/n ≥ C + c · 2^(−t/4) − A n^(−1/10).                    (1)

The matching upper bound Δ(n)/n ≤ C + O(2^(−t/4)) is [desk 3071, equation (14)](https://github.com/woud420/left-to-solve-biology/blob/2cbce0a37ad85e6f9ff45c29c6e696a3c49bfe28/evidence/tanglegram-maximum-crossing-number/woud420-15/README.md), applied with a=2^floor(t/2) and q=n/a². That work gave a lower correction of order 2^(−t). In particular, (1) gives

    Δ(n)/n − C = Θ(2^(−t/4))  whenever  2^t = o(n^(2/5)).

It also gives the same order as t grows for both the liminf and limsup of Δ(n)/n−C along odd multiples of 2^t with t fixed. It does not assert equality of these two limits or a positive correction for powers of two.

The proof uses both trees near their roots. If there is little excess over C, almost all labels must descend through equal splits for about half of t levels on both sides. Moreover the common counts in the resulting rectangles must be close to their product predictions even on the scale of individual units. One can then choose depths summing to t+1, where every product predicts half an odd integer. To obtain the needed scale, we count missed pairs and vary the bias only on selected large vertices.

### Inputs on projected trees

We use [desk 2694, revision 6ff856d](https://github.com/woud420/left-to-solve-biology/blob/6ff856d0c12a4df63b891fd092b8f00feaa53e9f/evidence/tanglegram-maximum-crossing-number/woud420-12/README.md) and desk 3071 linked above. Here are the precise inputs. All norms are Euclidean. Assume G≤4n, as otherwise (1) holds directly for sufficiently small c. Take B=floor(n^(4/5)). Call internal vertices with at most B labels below them small, the rest large. The blocks are the maximal subtrees of size at most B, including possible singletons. Partition the signed matrix M into

    A = small left by large right,
    F = transpose of large left by small right,
    D = large left by large right,
    E = small left by small right.

For a row of A, let v,w be the count vectors of its two children by right blocks, called colors, and put T=v+w, s=|T|, using |·| for total mass. The row d consists exactly of the determinants against the vertices of the tree obtained by contracting right blocks to leaves. Thus a right split X,Y of colors has entry v(X)w(Y)−v(Y)w(X). Empty colors and unary vertices may be suppressed, losing only zeros. If no color repeats in T, the corresponding row in E is zero. All definitions apply also to F with sides interchanged.

A column j is special for this row if exactly two labels in the row lie under j, one in each child of j and one in each child of the row. Then |d_j|=1. Let m count the special columns and let r be the sum of squares over the others. The special columns form an antichain since a strict ancestor of a special vertex already has two row labels in one child. Every color is a whole block represented by one leaf in the contracted tree. Thus the two special labels occupy different colors, neither of which occurs again in T. A repeat would put two labels in one child. In particular no special label in this row can participate in a pair counted by E, even if other colors repeat. The 2m special labels use 2m distinct colors, so 2m≤s. Write

    h = E |Σ_j d_j ε_j|,      ‖d‖/√2 ≤ h ≤ ‖d‖ = √(m+r)

for independent fair signs ε_j. The lower sign bound, valid for arbitrary vectors, is proved in “Sign estimates” of desk 2694. There also H_l, the mean absolute sum of l unit fair signs, satisfies

    H_l = l c_l ≥ g √(l−1/2)  for even l≥2,    g=√(2/π),
    H_l = H_(l+1)  for odd l,     H_(l+1)−H_l = c_l  for even l≥2.

For dyadic m≥2 let Q_m=(m/2)Σ_{i≥0} c_(m 2^i). Let φ linearly interpolate (√m,Q_m/√m), extending its first segment down to argument one. Use the potential

    P(v) = ‖v‖ φ(|v|/‖v‖) + ((1−1/√2)/2) |v| 1_{v has one color},
    L = P(v)+P(w)−P(T),    δ = h−L.

From desk 2694, (5), (8) and “Telescoping the potential”, and desk 3071, (4) and (5), we have

    δ ≥ 0,             r ≤ 68 h δ,                                (2)
    Σ_A L = C n−J_A,   Σ_F L = C n−J_F,   0 ≤ J=J_A+J_F=O(n^(9/10)).

Here the J terms sum the potentials of the small blocks' roots in each projection, and the block estimate uses G≤4n and the above B. The further inputs below apply only when both v,w use more than one color. With p=|v|/s and D₀=‖v‖+‖w‖−‖T‖, they are

    L ≤ g D₀/(2−√2),
    r ≥ 4 [ ‖v−pT‖²−m/2+2m(p−1/2)² ],
    (D₀/(2−√2))² ≤ m+r/2  when r<m.                              (3)

These are (3), (7) and “Converting variance to the loss in Euclidean norm” of desk 2694, equivalently (3), (10), (11) of desk 3071. They concern the same integer counts and special pairs as here.

Write δ_A and δ_F for the sums of δ in the two rectangles. We have

    X = (G−2Cn+J)/n ≥ (δ_A+δ_F)/n ≥ 0.                             (4)

Indeed choose fair independent large signs on both sides and optimize every small sign for its own row of A or F. Reversing all large right and small left signs together preserves those scores and reverses D and E. Thus G is at least the sum of the two expected scores.

### Choice of depths

Put H=ceil((t+1)/2) and K=2^H, so √(2^t) ≤ K ≤ 2√(2^t). It suffices to prove X ≥ c₀/√K for some c₀>0 when K≤n^(1/5)/2 and n is sufficiently large. In the complementary range the extra term of (1) is absorbed by its error using (4). Suppose for a contradiction there is a sequence n→∞ in the indicated range with

    √K X → 0.                                                     (5)

All estimates below are uniform on this sequence. At each depth d≤H write k=2^d. On either side call the root good. The children of a good vertex are good exactly when its two child sizes agree. A good vertex at depth d has n/k>B labels, so it is large. Call it continuing if its own split is equal, stopped otherwise. Every ancestor of a good vertex is continuing. A deep vertex at level d will mean any large vertex in the subtree of a good depth-d vertex, including that vertex itself.

### Counting labels missed by special pairs

For a continuing good right vertex j let μ(j) be half the number of its labels not in any special A pair for j. No label can occur twice for this fixed column, by the same ancestor argument as for a fixed row. Thus μ(j) is half its size minus the number of those pairs. Write μ_d for their total missed count Σ_j μ(j) over such j at depth d. We claim

    W_A = Σ_{d=0}^H μ_d / √(2^d) = O(δ_A + n (K/B)^(3/4)).           (6)

For any left subtree S write N_j(S) for its count under j, and ξ_j(S) for the signed difference between its counts in the two children of j. At the left split i with subtree S and children S₁,S₂ put

    u_ij = (|ξ_j(S₁)|+|ξ_j(S₂)|−|ξ_j(S)|)/2.

This is a nonnegative integer, positive only when the two child differences have opposite signs. Then it equals the smaller magnitude, and the determinant formula gives

    |M_ij| ≥ N_j(S) u_ij / 2,

where M_ij denotes the signed matrix entry. Summing u_ij over all left vertices gives half the size of j since the root difference is zero. Each special A pair contributes exactly one. Consequently μ(j) is precisely the remaining sum, over all large left vertices and the nonspecial small ones.

Consider entries with u_ij>0 at a depth d, k=2^d, and set s=|S|. Call them sparse when

    2 ≤ N_j(S) < η (s/k)^(3/4),     η=1/8,

and dense otherwise. We bound the dense contribution first.

* For a small i, at k≥s the nonspecial drops u_ij at this depth sum to at most min(r,s). Indeed u_ij≤|M_ij|≤M_ij² by integrality, and the columns at one depth have disjoint label sets. With the weights 1/√k this part sums to O(min(r,s)/√s).
* For k<s the dense nonspecial drops sum at one depth to at most

      (2/η) (k/s)^(3/4) min(r,√(k r)).

  Use the determinant inequality followed by integrality or Cauchy–Schwarz. Summing with the weights 1/√k over dyadic k<s gives O(min(r/√s,√r)). The combined bound for i is O(δ) by (2), using h≤√(s+r) and separating r≤s from r>s.
* For a large i use the same Cauchy–Schwarz bound with √r replaced by the norm of its row in D and k≤K<s. The weighted sum is O((K/B)^(3/4) ‖D_{i,*}‖). Summing row norms gives at most √2 G by choosing fair large right signs, optimizing the large left signs and taking unused signs fair.

For sparse entries fix j and take the maximal left subtrees among those entries. These are disjoint. Inside one of them, S, the sum of all drops is at most N_j(S)/2 by telescoping. For this S we have s>k and N_j(S)≤η s/k, hence

    N_j(S) ≤ η/(1−η) (s/k−N_j(S)).

For each ancestor v of j put e=depth(v). Repeated halving with the actual signed differences gives

    |s/k−N_j(S)| ≤ Σ_{v strict ancestor of j} 2^(e−d) |ξ_v(S)|.     (7)

Since N_j(S)≥2, no label of S can have a special A pair for v with a label outside S. The separating left vertex would already have two v labels in the child containing S. Pairs inside S cancel in ξ_v(S). Thus |ξ_v(S)| is bounded by the number of missed v labels in S, summing to at most 2 μ(v) over the disjoint S for this fixed j. A given v has at most 2^(d−e) descendants j at depth d. Therefore the sparse part of μ_d is at most

    η/(1−η) Σ_{e<d} μ_e.

With weights 1/√k this is at most (√2+1) W_A/7 after summing over d. Absorbing this proves (6). Define W_F in the other direction. In particular

    W_A + W_F = O(nY),    Y = X + (K/B)^(3/4),    √K Y → 0.          (8)

The last assertion follows from (5) and K≤n^(1/5)/2.

### A row under localized bias

Call a row tight when δ<h/1000. For such a row (2) implies r < 0.068(m+r), so m>0 and r<m. If m=1 then r=0. Contracting the sole special pair leaves only zero determinants. Thus all remaining color ratios v_i/T_i, with the pair treated as one color, are 1/2 by descending the tree. With extra colors both inputs would be mixed and (3) would give L≤g<0.999 h. Hence s=2 and no color repeats.

For a tight row with m≥2, both inputs are mixed since each has at least m distinct colors from the special pairs. Their contributions to ‖v−pT‖² are m(1/2+2(p−1/2)²). By (3) we get 1/4≤p≤3/4 and ‖v−pT‖²≤3m/4. Also D₀ is at least an absolute positive constant times √m by tightness, the sign bound and (3). Taking the tangent bound for the square root in the two norms for v=pT+(v−pT), w=(1−p)T−(v−pT) gives

    D₀ ≤ ‖v−pT‖²/(2p(1−p)‖T‖).

Thus s≤‖T‖²=O(m) by integrality. For **all** tight rows we have s=O(m) and both child sizes at most 3s/4. In particular tight sizes along a label path grow geometrically going upward.

Now suppose the independent signs on the row have means zero except on a selected subset, where their means have magnitudes at most ε≤1. Let m* be the number of selected special entries. For their signed sum S against d one can choose a sign σ, with extra randomness allowed, so

    E[σ S] ≥ L − O(δ) − O(ε² m*/√m)  for a tight row,
    E[σ S] ≥ L − O(δ)                 otherwise.                 (9)

Moreover E[σ]=0 whenever T has a repeated color. For a row that is not tight, take an independent fair sign and use L≤h≤1000δ. For a tight row with m=1 optimize its one entry to obtain h without a centering requirement.

In the remaining tight rows let l≥2 be the largest even integer ≤m. First

    H_l ≥ L−O(δ).

If r>0, (3) and the bound H_l≥g√(l−1/2) give L−H_l≤O(r/√m)=O(δ) by (2) and h≤√(2m). If r=0 and m is even this is immediate. If r=0 and m is odd, h=H_(m+1)≥g√(m+1/2) and L≤g√m by (3). Thus δ is at least a positive constant times 1/√m, while h−H_l=c_l≤1/√l.

Retain l of the special entries, b of them selected. For any real shift z the modulus of the characteristic function of S−z at u is at most

    |cos u|^(l−b) (1−(1−ε²)sin²u)^(b/2)
    ≤ (1−b/l)cos^l u + (b/l)(1−(1−ε²)sin²u)^(l/2)
    ≤ (1−ε² b/l) cos^l u + ε² b/l.

Use independence, the weighted arithmetic-geometric mean inequality, then convexity of the power l/2. Subtract the real part of the characteristic function from one and integrate with measure proportional to du/u² on u>0, normalized so the integral of 1−cos u is one. This integral is positive and finite, and by scaling the corresponding integral with argument ux equals |x|. Finite support allows termwise integration. We get

    E|S−z| ≥ (1−ε² b/l) H_l.

Choose σ positive above a median z and negative below it, randomizing on ties to give mean zero. Then E[σ S]=E|S−z|, proving (9) since b≤m* and H_l≤√l. This localizes the characteristic function argument of desk 3071, equation (9).

### Cost of bias below a good level

Fix d≤H and k=2^d. Select any subset I of the deep left vertices at level d. For the tight rows of F we claim

    Σ m*/√m = O(n/√k + W_F).                                     (10)

For rows of size s≥k distribute each summand over its 2m special labels, using m*≤m. Each label pays O(1/√s) and the tight sizes grow geometrically, so the sum here is O(n/√k).

For s<k take e=ceil(log₂ s)≤d. Each selected special pair lies in a single good left depth-e subtree j. Write N_j(S) for the common count with this right row S. Such a j has N_j(S)≥2 while s/2^e≤1. Therefore

    2m* ≤ Σ_j N_j(S) ≤ 2 Σ_j (N_j(S)−s/2^e),

summing just over good j with N_j(S)≥2. Apply (7) with sides interchanged. For an ancestor v at depth a<e, again |ξ_v(S)| is bounded by missed v labels in S. There are at most 2^(e−a) possible descendants j for v, cancelling its weight. For fixed e each label lies in only O(1) tight rows of sizes in (2^(e−1),2^e]. Thus the total of m* over these rows is O(Σ_{a<e} μ_a) with μ_a taken on the left side. Divide by √m, comparable to √(2^e), and sum over e. The geometric series gives O(W_F), proving (10).

### Consequences for determinant mass

Let I be as above, J′ any set of at most k large right vertices, and write |D[I,J′]|₁ for the sum of absolute entries in their rectangle. Put

    R_d = (√k Y)^(1/2),     so  max_{d≤H} R_d = R_H → 0.

We have

    |D[I,J′]|₁ = O(n R_d).                                       (11)

Choose fair independent large right signs y and optimize the small left signs deterministically against A. Conditional on y choose independent large left signs x of means ε sign(Σ_{j∈J′} D_ij y_j) on I, zero elsewhere. Choose the small right signs by (9) conditional on y. The expected E score vanishes since every nonzero column has a repeated color in the corresponding F row, hence a conditionally centered sign. The A score has expectation Σ_A h. The F score has expectation at least C n−J_F−O(δ_F)−O(ε²(n/√k+W_F)) by (9),(10). The D score has expectation at least ε |D[I,J′]|₁/√(2k) by the fair sign bound on the selected columns and independence of the other columns. Thus by (4),(8),

    ε |D[I,J′]|₁/√(2k) = O(n(Y+ε²/√k)).

Take ε=R_d, positive and eventually ≤1, to get (11). This also applies with sides exchanged. In particular the rectangle of any two good levels has absolute mass o(n) uniformly, by biasing the deeper side.

For at most k good right columns at depth d we also have

    Σ |A_ij| over their nonspecial entries = O(n R_d).           (12)

For each row the sum is at most min(r,√(kr)). If the row is not tight, √r≤√2 h≤1000√2 δ. For tight rows with m≤k use r≤68 h δ=O(√k δ). These contributions total O(√k n X)=O(n R_d²). For tight rows with m>k we have Σ h=O(n/√k) by the same geometric path count used in (10), since h=O(√s). Thus their total is at most

    Σ √(kr) ≤ √(68 k (Σ h)(Σ δ)) = O(n R_d)

by (2),(4). This proves (12).

### Unequal splits are scarce on the good levels

For two vertices u,v on opposite sides denote the common count by N_uv. For good u,v at depths d,e≤H we first note

    N_uv = (1+o(1)) n / 2^(d+e)                                  (13)

uniformly. Indeed all entries of M have absolute value at most G≤4n, by taking the unused signs fair. At good children u′,v′ the exact formula is

    N_{u′v′} = (N_{u′v} N_{uv′} ± D_uv) / N_uv

when N_uv>0. Induct on a=d+e to bound the relative error by 16·4^a/n. It is zero on the axes. For a child pair of depth sum a put z=16·4^a/n. The two marginal errors are each at most z/4 and the parent error at most z/16. After normalizing the numerator by the product of the predicted margins, the determinant contributes at most 4^a/n. Thus the new error is at most

    (z/2+z²/16+z/16+z/16)/(1−z/16) ≤ z

for large n since 4^(2H)/n=K⁴/n→0. This also ensures positivity in the induction.

Write U_d^R for the fraction of labels under good right vertices stopped at depth d, and U_d^L for the analogous left fraction. Consider the full columns of M at these right stops. Contract every earlier good left stop, at depths strictly less than d, to a single leaf. We give a lower bound on the remaining absolute mass. For a column j of size s color the relevant left labels by the two children of j and discard unrelated labels. Give each leaf of the contracted tree the two counts as weights. At each left split let a,b be the gcds of the two child vectors and c the gcd of their sum. A nonzero determinant has magnitude at least ab≥a+b−c, and a zero determinant implies c=a+b since both vectors are multiples of the same primitive vector. Empty vectors contribute zero, taking gcd(0,0)=0. Thus the sum of absolute entries is at least the sum of leaf gcds minus the root gcd, by the argument of [desk 2784](https://github.com/woud420/left-to-solve-biology/blob/9f35906cbc4da3766d5cabd94e402d9b30d7e635/evidence/tanglegram-maximum-crossing-number/woud420-13/README.md).

The root gcd is at most s/3 by inequality of the two positive child sizes. Each uncontracted label still contributes one. Summing over these columns, (13) bounds the lost labels in contracted leaves by (1+o(1)) n U_d^R Σ_{e<d} U_e^L. The surviving absolute mass is therefore at least

    n U_d^R (2/3−(1+o(1)) Σ_{e<d} U_e^L).

The special A entries contribute at most n U_d^R/2. The nonspecial ones contribute O(n R_d) by (12). Among surviving large left vertices, those at depths <d number less than k, so use (11) biasing the right stops. All others are deep left vertices at level d, so use (11) biasing those. We get

    U_d^R (1/6−(1+o(1)) Σ_{e<d} U_e^L) ≤ O(R_d),                   (14)

and likewise with sides exchanged. Both sums of stopped fractions through depth H are o(1). Indeed until one of them exceeds 1/24 the factors on the left are at least 1/12 for large n, and the sum of the bounds, including any first exceeding term, is O(Σ_{d≤H} R_d)=O(R_H)=o(1). This rules out such an excess. Consequently good vertices cover a 1−o(1) fraction of labels at every depth through H on each side.

### Contradiction from integer intersections

Take d,e≤H with d+e=t+1. For a continuing good left vertex u at depth r<d with children u₀,u₁ put

    B(u,v) = N_{u₀v}−N_{u₁v}.

It vanishes at the right root. For a good child w of a good right vertex v the determinant identity gives

    B(u,w) = (N_uw/N_uv) B(u,v) ± 2 D_uv/N_uv.

Sum absolute values over the chosen u and right good levels. Passing from level a to a+1 the old contributions do not increase since the two fractions sum to one, and the additional total is at most

    O(2^(r+a)/n) Σ_{u,v} |D_uv| = o(2^(r+a))

by (11) and (13), uniformly for 0≤a<e. Summing geometrically, Σ |B(u,v)| at level e is o(2^(r+e)). Now keep the right level e and descend the left tree from its root. At the root the total absolute deviation from the product counts is zero. At the step from r to r+1, each child count is half the parent count plus or minus B(u,v)/2. The total absolute deviation over good pairs increases by at most Σ|B(u,v)|. Another geometric sum gives

    Σ_{good u,v at depths d,e} |N_uv − n/2^(d+e)| = o(2^(d+e)).

But there are (1−o(1))2^(d+e) such pairs by (14), and n/2^(d+e) is a half integer. Every term is at least 1/2. This contradiction excludes (5). Hence inf √K X stays bounded away from zero in the stated range as n grows. Rearranging (4) gives G/(2n)=C+X/2−J/(2n). Here J/(2n)=O(n^(−1/10)) and 1/√K ≥ 2^(−t/4)/√2. Taking the minimum over the tanglegrams, using the complementary range and G>4n cases above, proves (1). Enlarge A for any finitely many remaining n.

## Dependencies and scope

The finite grid builds on [TheBeems, PR 184](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/184), [atlasruntime, desk 2150](https://github.com/atlasruntime/left-to-solve-biology/blob/e174d912b94bdaaa74ca09257821c6b4df3e11a7/evidence/tanglegram-maximum-crossing-number/atlasruntime-1/README.md), [mv2sa, desk 2546](https://github.com/mv2sa/left-to-solve-biology/blob/f952f3e3071a3c118628932235c84485a5745b1d/evidence/tanglegram-maximum-crossing-number/mv2sa-2/README.md), and my [desk 3041](https://github.com/woud420/left-to-solve-biology/blob/7ffc794abd7de0a1d4b7e815b69508331425dec0/evidence/tanglegram-maximum-crossing-number/woud420-14/README.md) and desk 3071. The code reuses the marked-shape and coupled-distribution routines of desk 3071, changing weights, payoffs and exclusions. Here the proof uses a new four-attachment construction, a two-coordinate sign bound for its central comparisons and direct variable elimination on the whole witness. The unrestricted estimates use the potential and row bounds from desks 2694 and 3071 at the linked revisions. I use the upper estimate of desk 3071 as stated there, which builds on [npnelson, PR 291](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/291) and [PR 294](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/294). Developed with OpenAI Codex. Adapted exposition is shared under [CC BY-SA 4.0](https://creativecommons.org/licenses/by-sa/4.0/).
