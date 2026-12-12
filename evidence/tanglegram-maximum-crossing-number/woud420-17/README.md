# The second-order deficit at powers of two and an improved 131,072-leaf tanglegram

The exact interval **[4294755648,4294755648]** certifies the minimum crossing count of the emitted tanglegram. Thus **γ(131072) ≥ 4,294,755,648**. This improves [desk 2694](https://github.com/woud420/left-to-solve-biology/blob/6ff856d0c12a4df63b891fd092b8f00feaa53e9f/evidence/tanglegram-maximum-crossing-number/woud420-12/README.md) by 168 crossings. The new 32-, 64- and 128-row blocks save 24, 128 and 16 respectively. The unrestricted maximum at this order remains open.

Two further results concern the unrestricted maximum for growing n. Write Δ(n)=binom(n,2)/2−γ(n), t=ν₂(n), and C=(1/2)Σ_{j≥0} c_(2^j)≈1.41234243 with c₁=1 and c_m=binom(m,m/2)/2^m for even m.

* **At powers of two, C n−Δ(n)=Θ(n^(3/4)).** In fact C n−Δ(n)≥(2/5)n^(3/4) for all sufficiently large powers of two.
* **When the odd part tends to infinity, Δ(n)/n−C=Θ(2^(−t/4)).** I prove Δ(n)/n≥C+c·2^(−t/4)−O(n^(−1/4)) for all n and some absolute c>0. This matches the earlier upper bound to constant factors in that regime.

The finite certificate and the two asymptotic proofs require separate review. The lower argument estimates block costs at the square-root cutoff using weighted unequal splits. The upper argument combines orthogonal blocks and a random estimate sharp enough to determine the sign of the error.

## Signed agreement

Use the matching edges as common leaf labels of the two trees. Fix reference orders. If an internal split on the left has child sets A,B and one on the right has child sets E,F, define

    M[(A,B),(E,F)] = |A∩E| |B∩F| − |A∩F| |B∩E|.

The two terms count agreements and disagreements for pairs whose lowest common ancestors are the indicated splits. A flip of either split negates these contributions. Every pair occurs once. Consequently

    G = max_{x,y} xᵀ M y = binom(n,2) − 2 crt(T),

with independent signs at all internal vertices on both sides. Thus Δ(n) is the minimum of G/2 over all size-n tanglegrams.

## The finite matching

Run `python3 -I run.py` using Python 3.12. This deterministic computation uses standard-library integer arithmetic. The output gives the block scores, the two parent arrays and matching in a compact format, then the exact interval. Use `python3 -I run.py --full` for the uncompressed parent arrays and matching. Vertices are in heap order from zero. In each tree the root has parent −1 and vertex j>0 has parent floor((j−1)/2). Leaf label x is vertex n−1+x, with 0 ≤ x < n. The matching array at x is its partner's label. In the compact form apply Python's base64.b85decode then zlib.decompress to each field. Each tree is encoded as successive one-byte differences of the parent array, starting from the implicit first value −1. The matching is a sequence of unsigned three-byte little-endian integers.

### Prefix boxes

For n = 2^d label the leaves by d-bit strings, most significant bit first. At depths k,t with k+t = d−1 choose any sign matrix with rows indexed by k-bit prefixes p and columns by t-bit prefixes q. Write an entry as (−1)^h(p,q). Given the left label x, compute the right label y from its first bit to its last, using

    y_(t+1) = x_(k+1) XOR h(p,q).

Here p,q are the already available prefixes of x,y. Fixing the first k bits of x and first d−k bits of y recovers the remaining bits of x uniquely. The last given bit of y determines x_(k+1), then the preceding bit determines x_(k+2), and so on. Thus every box at depth sum d contains exactly one match. In particular the matching is a bijection.

At depth sums at most d−2 all four child counts are equal, by subdividing each box to depth sum d. At sums at least d there is at most one match. At sum d−1 each box contains two matches in opposite cells, and its determinant is the chosen sign. Thus each matrix A contributes independently to G, with value

    B(A) = max_{x_i = ±1} ‖Aᵀ x‖₁,

since the column signs maximize each dot product separately. The opposite-depth block can be selected to be its transpose with the same value.

### Block calculations

For d=17 use m = 2^k rows and b = 65536/m columns for k = 0,…,8. Each column mask uses bit i for row i and bit 1 for a negative entry. Use the transposes on the other side of the central square. Here are the nine maxima in order.

    65536, 32768, 24576, 17920, 12880, 9344, 7680, 6128, 4096

For m ≤ 8 we cycle through all masks up to negation and test all row signs. The larger calculations use the binary Walsh matrix H of the relevant order, with H[i,j] = (−1)^(i·j) for binary dot product. Its columns are orthogonal by summing over a differing bit.

**16 and 32 rows.** Construct a binary subspace U of column masks which includes the all-ones vector. Use all elements with bit 0 clear as columns. For 16 rows use the dimension-13 kernel of the three equations given by Walsh masks 1, 2, 4. For 32 rows use the dimension-12 span of the all-ones vector, the five linear Walsh masks and the six masks in SHIFTS. The program checks ranks and closure under complement.

For a mask z let f(z) = |m − 2 wt(z)|. The objective at row mask x is half the sum of f(x+y) over y in U, since f is invariant under complementation. With V the binary orthogonal complement of U it equals

    (1/(2|V|)) Σ_{z in V} (−1)^(x·z) K_(wt(z)),
    K_r = Σ_{i=0}^r Σ_{j=0}^{m−r} (−1)^i binom(r,i) binom(m−r,j) |m−2(i+j)|.

Indeed K_r is the sum of f(w)(−1)^(w·z) over all w, split by weights on and off the support of z. Summing the characters over V gives |V| for x+w in U and zero otherwise, by pairing with a character of opposite sign in the latter case.

The routine `dual` performs binary elimination and returns a basis of the kernel with an identity matrix on the free coordinates. Enumerating V in binary basis order, the repeated sum and difference operations of `transform` perform the character sum one bit at a time. Every output index is attainable by setting the free coordinates of x to those index bits. This takes at most 2^20 outputs and yields both the exact maximum and an attaining mask.

### A Walsh pair with up to half a square root of the rows switched

Let m=L² with L a power of two ≥2. Let H be the Walsh matrix of order m. Pair H with a copy having the signs of r≤L/2 rows reversed. Require that the switched row indices have distinct residues modulo L/2. Then the exact maximum for the concatenated pair is

    (2m−2r)L.

Here is a proof by orthogonality on smaller Walsh matrices. Given row signs, let P and Q be their Walsh sums from the unswitched and switched positions respectively, functions on the column indices. The paired score is

    Σ_y (|P(y)+Q(y)|+|P(y)−Q(y)|) = 2 Σ_y max(|P(y)|,|Q(y)|).

At each y let z(y) be an integer nearest P(y)/L. Then

    2L max(|P|,|Q|) ≤ L² + P² − (P−Lz)².

For |P|≥|Q| compare the squared distance with (|P|−L)². Otherwise |P|≤|Q|≤r≤L/2 so the right hand side equals L².

Put b=L/2. Fix the high bits of y, letting its low log₂ b bits vary. On this slice the inverse Walsh transform of P of length b at index i is a sum of signs over the unswitched rows congruent to i modulo b, each sign modified by the fixed high bits. The full number of rows in that class is m/b=2L, even. Hence at the r switched residues the inverse transform is odd. The inverse transform of Lz consists of even integers since its factor L/b is two. Parseval on the slice gives the mean square of P−Lz at least r. Summing slices and using Σ P²=m(m−r) proves the upper bound on the paired score.

For attainment, split a row index into equal bit strings u,v. The signs (−1)^(u·v) have Walsh magnitudes L, as summing over v against any column first leaves a single term. Switching r positions changes each Walsh sum by at most 2r≤L, so the old optimal column signs still optimize the columns after the switch, allowing ties. More explicitly, if f is the row vector and g the switched one then the switched absolute sum is ⟨Hᵀ f/L,Hᵀ g⟩=L(m−2r). This gives equality.

For 64 rows the program takes eight copies of this pair, r=4 with rows 0,1,2,3 switched. The maximum is 8·960=7680. For 256 rows it takes H alone with maximum 256·16 by Cauchy–Schwarz and the same attaining signs.

### 128 rows by a ternary distance bound

First make a 32 by 128 matrix R. Interpret each of the four binary strings in SEEDS as signs and take all its translates, putting the value at i XOR j in row i of column j within its group. Row sums are 24 and column sums 6. The matrix of translates acts on each Walsh column by the corresponding Walsh coefficient, by changing the summation index. Thus the eigenvalues of R Rᵀ are sums of squares of the four coefficients at each frequency. The checker verifies a maximum of 144.

Over the field of three elements the row span of R has dimension 31 and every nonzero vector in it has at least 20 nonzero coordinates. Here is the exact check.

* The rows sum to zero modulo three by the column sums. For each of four disjoint sets of 31 positions in INFO, `ternary_check` reduces the first 31 rows to a basis with the identity in those positions. The identity is explicitly checked. Thus the only row relation is the constant one up to scalar multiples.
* If a nonzero vector had at most 19 nonzero positions, on at least one of the four sets it would have at most four. Its entries there are exactly its coefficients in the corresponding basis. The procedure `extend` tries every nonempty subset of at most four basis rows in increasing order and either nonzero multiplier for each row.
* The two bit sets of a vector are the positions of residues one and two. Swapping them negates the vector. In the sum, positions with residue one come from (1,0), (0,1) or (2,2), and those with residue two from (2,0), (0,2) or (1,1). This explains the two bit expressions. Their union always has at least 20 bits in the tested cases.

Let H₄ be the Walsh matrix of order four and A₀=R⊗H₄, replacing every sign by that sign times H₄. Change R[0,1] from +1 to −1 to obtain the final tensor matrix A. This changes a single four by four submatrix. For any row and column signs the score can increase by at most 16 since H₄ has maximum eight. We prove the sharper result B(A)=6128.

Given a row sign vector x, write y=A₀ᵀ x and S=Σ |y_j|. The eigenvalue bound gives ‖y‖²≤576·128, hence

    Σ_j (|y_j|−12)² ≤ 24(6144−S).

If x has an odd number of negative signs, all y_j are two modulo four since the column sums of A₀ are 24 or zero. This costs at least 4·512 on the left. Otherwise each y_j is divisible by four. Then S is divisible by eight, as |y_j|≡y_j modulo eight and the row sums of A₀ are 96 or zero.

In this even case split x into four vectors of length 32 by its index modulo four. If some vector is nonconstant, multiplying it by Rᵀ gives at least 20 entries nonzero modulo three, by the relation and distance checks. Therefore on at least 20 groups of four entries in y, at least one entry is nonzero modulo three, since H₄ is invertible modulo three. Each such group pays at least 32 in the sum of squares. Indeed it cannot have all magnitudes 12. A cost strictly between zero and 32 would require three magnitudes 12 and one of 8 or 16. The sum of those four signed entries would be four modulo eight, impossible since each group comes by applying H₄ᵀ to four even integers and has sum divisible by eight.

Thus for nonconstant components, S≤6144−640/24 and S is a multiple of eight in the even case, giving S≤6112. The odd case is stronger. After the perturbation this bounds the score by 6128. If all four components are constant, say given by a four-sign vector z, the final score after optimizing columns is

    (127·6 + 4) ‖H₄ᵀ z‖₁ ≤ 766·8 = 6128.

The choice z=(1,1,1,−1) attains it.

### Checks of the whole witness

The program constructs each sign block from its defining data and verifies the score of the claimed row signs by evaluating all columns. Counting each block twice except the central square gives G=357760. It builds the matching, checks all prefix boxes of depth sum 17, and turns the attaining signs into two orders by traversing the trees. A binary indexed tree counts inversions from right to left, adding the number of smaller ranks already encountered. The count equals (binom(131072,2)−357760)/2=4294755648.

I also performed a separate local replay. It decoded the printed arrays, checked the full output agrees, recovered the signed blocks from common counts and verified the transpose pairs. It used a binomial transform recurrence for the linear blocks, exact rational elimination for 144I−R Rᵀ and different sets of 31 positions with bytewise ternary enumeration. A merge sort inversion count again gave 4294755648.

## A quarter-power error for the unrestricted maximum

Write t=ν₂(n) for the exponent of two dividing n and Δ(n)=binom(n,2)/2−γ(n). With the notation of the agreement score above, Δ(n) is the minimum of G/2 over all the tanglegrams of size n. Put

    C = (1/2) Σ_{a≥0} c_(2^a) ≈ 1.41234243,
    c₁ = 1,    c_m = binom(m,m/2)/2^m  for positive even m.

I prove that for absolute c>0 and A<∞,

    Δ(n)/n ≥ C + c · 2^(−t/4) − A n^(−1/4).                     (1)

The upper bound Δ(n)/n ≤ C + O(2^(−t/4)) is [desk 3071, equation (14)](https://github.com/woud420/left-to-solve-biology/blob/2cbce0a37ad85e6f9ff45c29c6e696a3c49bfe28/evidence/tanglegram-maximum-crossing-number/woud420-15/README.md), with a=2^floor(t/2), q=n/a². Thus

    Δ(n)/n − C = Θ(2^(−t/4)) whenever n/2^t → ∞.

In fact, writing q=n/2^t, the subtracted error in (1) is A q^(−1/4)·2^(−t/4). Taking q sufficiently large makes it at most half of the positive correction. Also Δ(2^k)=C·2^k+O(2^(3k/4)), and the same error rate Δ(n)=Cn+O(n^(3/4)) holds along every fixed odd multiple of powers of two. The last section determines the sign and order of the correction on powers of two.

[Desk 3130](https://github.com/woud420/left-to-solve-biology/blob/1597bcf6d675361da423ea4362f1eb4e2ea7be11/evidence/tanglegram-maximum-crossing-number/woud420-16/README.md) had a remainder O(n^(−1/10)), enough for a matching power when 2^t=o(n^(2/5)). Here the main difficulty is to control both projected block costs at the smaller block cutoff √n. I use a weighted sum over unequal splits, with a single varying bias estimate that controls the same large vertices which create the block costs. This gives a bound on the number of blocks in terms of the excess score. Finally an averaged argument compares common counts with half integers without a uniform positive lower bound on the counts.

### Projected rows and the excess score

We use [desk 2694, revision 6ff856d](https://github.com/woud420/left-to-solve-biology/blob/6ff856d0c12a4df63b891fd092b8f00feaa53e9f/evidence/tanglegram-maximum-crossing-number/woud420-12/README.md) and desk 3071 linked above. Here are the precise inputs. All norms are Euclidean. Assume G≤4n, as otherwise (1) holds directly for sufficiently small c. Take B=floor(√n). Call internal vertices with at most B labels below them small, the rest large. The blocks are the maximal subtrees of size at most B, including possible singletons. Partition the signed matrix M into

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

Desk 2694, (5) and “The potential on a subtree”, and desk 3071, (5), give

    δ ≥ 0,             r ≤ 68 h δ,                           (2)
    P(v) = C |v| for single-color v,    0 ≤ P(v) = O(‖v‖).

These are local statements for arbitrary integer counts, independent of the cutoff B. Let J_A be the sum of the potentials at the left block roots, with counts by right blocks. Define J_F conversely and J=J_A+J_F. Telescoping gives Σ_A L=C n−J_A and Σ_F L=C n−J_F even for singleton blocks. We will need a new bound on J.

The further inputs below apply when both v,w use more than one color. With p=|v|/s and D₀=‖v‖+‖w‖−‖T‖, they are

    L ≤ g D₀/(2−√2),
    r ≥ 4 [ ‖v−pT‖²−m/2+2m(p−1/2)² ],
    (D₀/(2−√2))² ≤ m+r/2  when r<m.                              (3)

These are (3), (7) and “Converting variance to the loss in Euclidean norm” of desk 2694, equivalently (3), (10), (11) of desk 3071. They concern the same integer counts and special pairs as here.

Write δ_A and δ_F for the sums of δ in the two rectangles. We have

    X = (G−2Cn+J)/n ≥ (δ_A+δ_F)/n ≥ 0.                             (4)

Indeed choose fair independent large signs on both sides and optimize every small sign for its own row of A or F. Reversing all large right and small left signs together preserves those scores and reverses D and E. Thus G is at least the sum of the two expected scores.

### Good vertices and weighted counts

Fix an integer H≥1 with K=2^H≤√n/2. Write k=2^d at depth d. On either side call the root good. Give a good vertex two good children if its split is equal and its depth is <H, and none otherwise. Good vertices at depth d have n/k>B labels, so are large. Use the following classes.

* A continuing vertex is good with good children.
* A stop is a good vertex at depth <H with an unequal split.
* The frontier consists of stops and all good vertices at depth H. The labels below the frontier partition all labels.
* The remaining large vertices, meaning all large vertices other than the continuing ones, include the frontier and any large descendants. Call their set I on the side under consideration.

At a good vertex j on the right, special pairs in A for column j are disjoint, by the same ancestor argument as for a fixed row. Define μ(j) to be half the number of labels of j not in these pairs. For a good left vertex use special pairs in F. Put

    W_R = (1/n) Σ_{continuing right j} μ(j)/√(2^depth(j)),
    U_R = Σ_{right stops j} (|j|/n)/√(2^depth(j)),                (5)
    W = W_L + W_R,     U = U_L + U_R,     V = W + U + 1/√K,

using |j| for the size of its clade. For any large vertex i let ρ_i be the Euclidean norm of its row of D, taking the transpose on the right. We first prove the simultaneous bound

    W + U + (1/n) Σ_{i in either I} ρ_i
        = O(X + √(X/√K)).                                       (6)

All constants are absolute.

### Tight rows and unused labels

Call a row tight when δ<h/1000. For such a row (2) implies r < 0.068(m+r), so m>0 and r<m. If m=1 then r=0. Contracting the sole special pair leaves only zero determinants. Thus all remaining color ratios v_i/T_i, with the pair treated as one color, are 1/2 by descending the tree. With extra colors both inputs would be mixed and (3) would give L≤g<0.999 h. Hence s=2 and no color repeats.

For a tight row with m≥2, both inputs are mixed since each has at least m distinct colors from the special pairs. Their contributions to ‖v−pT‖² are m(1/2+2(p−1/2)²). By (3) we get 1/4≤p≤3/4 and ‖v−pT‖²≤3m/4. Also D₀ is at least an absolute positive constant times √m by tightness, the sign bound and (3). Taking the tangent bound for the square root in the two norms for v=pT+(v−pT), w=(1−p)T−(v−pT) gives

    D₀ ≤ ‖v−pT‖²/(2p(1−p)‖T‖).

Thus s≤‖T‖²=O(m) by integrality. For **all** tight rows we have s=O(m) and both child sizes at most 3s/4. In particular tight sizes along a label path grow geometrically going upward.

We need an additional estimate for a tight row. Let q=s−2m count its labels outside special pairs. Then

    q = O(√m δ).                                                  (7)

Suppose q>0, so m≥2. On the colors outside special pairs we have ‖v−pT‖²≤r/4 by (3) and the contribution from the pairs. Since (p−1/2)²≤r/(16m) and ‖T‖²=O(m), the squared norm of v−w on these remaining colors is O(r). Hence ‖v−w‖²≤2m+O(r). By Cauchy–Schwarz,

    D₀ ≤ √(‖T‖²+‖v−w‖²) − ‖T‖
       ≤ √(4m+q) − √(2m+q) + O(r/√m)
       ≤ (2−√2)√m − c₁′ q/√m + O(r/√m)

for an absolute c₁′>0. Here ‖T‖²≥2m+q, and the magnitude of the derivative of the difference of square roots with respect to q is bounded below by an absolute positive multiple of 1/√m on q=O(m). Since h≥H_m≥g√(m−1/2) by adding independent mean-zero terms, (3) implies q=O(1+r+√m δ).

For r>0 the constant is absorbed by r=O(√m δ) using (2). For r=0 contract the special pairs. Every remaining split has zero determinant, so every remaining color has equal child counts by descending from the common proportion 1/2. Hence ‖T‖²≥2m+4, ‖v−w‖²=2m and

    D₀/(2−√2) ≤ (√(4m+4)−√(2m+4))/(2−√2) ≤ m/√(m+1).

Rationalize the numerator for the last step. As m−1/2−m²/(m+1)≥1/6 for m≥2, we get δ bounded below by a positive multiple of 1/√m. This absorbs the constant again and proves (7).

### Choosing different biases at different vertices

For each large left i define a weight b_i. Sum 1/√m over all tight F rows in which i is special. On the right use A instead. For arbitrary weights w_i∈[0,1] on the large vertices of one side we claim

    (1/n) Σ_i w_i ρ_i = O(X + √(X · (1/n) Σ_i w_i² b_i)).           (8)

Take the left side for the weights. Choose large right signs y independently and fairly. Optimize each small left sign deterministically against A, obtaining expected score Σ_A h. Given y choose large left signs x independently with means

    λ w_i sign((D y)_i),    0<λ≤1,

where sign(0)=1. Then the D score has expectation at least (λ/√2) Σ_i w_i ρ_i by the fair sign bound.

Here is the extension of desk 3130, equation (9), for different biases. For an F row with signed sum S against x, we can choose a small right sign σ so that, conditionally on y,

    E[σ S] ≥ L − O(δ) − O(λ² Σ_{special i} w_i² / √m)

with the last loss omitted unless the row is tight. Moreover E[σ]=0 whenever a color repeats. On a row that is not tight use a fair independent sign and L≤h≤1000δ. For a tight row with m=1 there is no repeated color and we optimize its sole nonzero coefficient.

In the remaining tight rows let l≥2 be the largest even integer ≤m. First

    H_l ≥ L−O(δ).

If r>0, (3) and the bound H_l≥g√(l−1/2) give L−H_l≤O(r/√m)=O(δ) by (2) and h≤√(2m). If r=0 and m is even this is immediate. If r=0 and m is odd, h=H_(m+1)≥g√(m+1/2) and L≤g√m by (3). Thus δ is at least a positive constant times 1/√m, while h−H_l=c_l≤1/√l.

Retain l of the special entries and let a be the mean of λ² w_i² over them. For any real shift z, independence bounds the modulus of the conditional characteristic function of S−z at u by

    Π_{retained i} √(cos²u + λ² w_i² sin²u)
      ≤ (cos²u + a sin²u)^(l/2)
      ≤ (1−a) cos^l u + a,

by the arithmetic-geometric mean inequality and convexity. Integrate one minus the real part with respect to du/u² on u>0, normalized so the integral of 1−cos u is one. This normalization exists by the behavior at zero and infinity. Scaling gives integral |x| for 1−cos(ux), and the distributions have finite support. Therefore E|S−z|≥(1−a)H_l. Use z a conditional median and take σ positive above it and negative below it, randomizing at equality for conditional mean zero. This gives E[σ S]=E|S−z| and the required estimate by H_l≤√l.

The E score has expectation zero since every nonzero column corresponds to an F row with a repeated color. Summing the bounds on the four rectangles and using (4) gives

    λ Σ_i w_i ρ_i = O(n X + λ² Σ_i w_i² b_i).

Minimizing after division by λ gives (8), using λ=1 if nX≥Σ_i w_i² b_i and the square root of their ratio otherwise, with a limit if X=0.

### What the bias costs below a collection of good vertices

For a good vertex j and an opposite subtree S write N_j(S) for the common count and ξ_j(S) for its difference between the two children of j. If j is at depth d then

    |N_j(S)−|S|/2^d| ≤ Σ_{v strict ancestor of j} 2^(depth(v)−d) |ξ_v(S)|.   (9)

Indeed each step halves the previous count plus or minus its child difference. When N_j(S)≥2, the term |ξ_v(S)| is at most the number of labels of S missed by special pairs at v. No label of S can have a special pair for v outside S. The separating vertex on the opposite side would already have two v labels in the same child. Pairs inside S cancel in ξ_v(S). Summing over all labels below v, the number missed is 2μ(v).

Let J′ be any antichain of good vertices on one side. Take all large i in their subtrees, including J′ themselves. Then

    (1/n) Σ_i b_i = O(W + Σ_{j∈J′} (|j|/n)/√(2^depth(j))).            (10)

A special pair counted here belongs to one j∈J′. Let d be its depth and s the size of the opposite tight row. For s≥2^d distribute the cost 1/√m over the two labels. Each pays O(1/√s). The sizes along each path grow geometrically, giving O(1/√(2^d)) per label.

For s<2^d take e=ceil(log₂ s). Both labels are in the same good ancestor u at level e, allowing u=j. Thus N_u(S)≥2 with s/2^e≤1. For this row S the total number of such labels is at most

    Σ_{u} N_u(S) ≤ 2 Σ_{u} (N_u(S)−s/2^e),

summing over all good u at level e with N_u(S)≥2 just once, regardless of d. Use (9). A continuing v at depth a<e has at most 2^(e−a) descendants u, cancelling its weight. For fixed e each label is in only O(1) tight rows of sizes in (2^(e−1),2^e]. Thus these rows together give at most O(Σ_{v continuing, depth(v)<e} μ(v)) such labels. Multiply by O(1/√(2^e)) for the cost and sum geometrically over e. This gives O(nW), proving (10).

In particular, the frontier gives (1/n) Σ_{i∈I} b_i=O(V). Taking a whole good level d shows that the continuing vertices of depths ≥d on either one side have total b_i at most O(n(W+1/√(2^d))). Put

    Y = X + √(X V).

Applying (8) to the indicator of I gives (1/n) Σ_{i∈I} ρ_i=O(Y). Further applications will bound W and U.

### Continuing vertices and missed labels

We prove W=O(Y). Consider a continuing right vertex j at depth d, k=2^d. At a left vertex i with subtree S of size s and children S₁,S₂ put

    u_ij = (|ξ_j(S₁)|+|ξ_j(S₂)|−|ξ_j(S)|)/2.

This nonnegative integer is positive only for opposite nonzero signs of the child differences. It then equals the smaller magnitude. Expanding the determinant in terms of the differences gives

    |M_ij| ≥ N_j(S) u_ij / 2.

The sum of u_ij over all left vertices equals |j|/2 by telescoping since j has equal children. Each special A entry contributes one. Hence the remaining sum over large i and nonspecial small i is exactly μ(j).

Here we retain the size-dependent weight in the count from desk 3130, equation (6). For u_ij>0 set η=1/8 and call an entry sparse if

    2 ≤ N_j(S) < η (s/k)^(3/4),

and dense otherwise. For a small i, at each depth with k≥s the nonspecial drops sum to at most min(r,s). Indeed u_ij≤|M_ij|≤M_ij² and the level's columns have disjoint labels. Summing with weights 1/√k gives O(min(r,s)/√s). At depths k<s the dense nonspecial drops sum at one depth to at most

    (2/η)(k/s)^(3/4) min(r,√(k r))

by the determinant inequality followed by integrality or Cauchy–Schwarz. With weights 1/√k this sums geometrically to O(min(r/√s,√r)). Together these bounds are O(δ) by (2), separating r≤s from r>s and using h≤√(s+r).

For a large i all relevant levels have k≤K<s. With the same Cauchy–Schwarz argument the weighted dense contribution is O(w_i ρ_i) for w_i=(K/s)^(3/4). We have (1/n) Σ_i w_i² b_i=O(V). Indeed on I use w_i≤1 and (10) at the frontier. At the continuing level with l=2^depth(i), w_i²=(K l/n)^(3/2)≤(l/K)^(3/2). Its contribution is O((l/K)^(3/2)(W+1/√l)) by (10), summing geometrically to O(V). Thus all dense contributions sum to O(nY) by (8) and (4).

For sparse entries fix j and take their maximal left subtrees S. These are disjoint. Inside each one the sum of all drops is at most N_j(S)/2 by telescoping. Since s>k and N_j(S)≤η s/k,

    N_j(S) ≤ η/(1−η) (s/k−N_j(S)).

Apply (9). For each ancestor v of j, |ξ_v(S)| sums over these disjoint S to at most 2μ(v), because N_j(S)≥2. There are at most 2^(d−a) descendants j at depth d for v at depth a. Thus the sparse part summed over j at depth d is at most

    η/(1−η) Σ_{v continuing on right, depth(v)<d} μ(v).

With weights 1/√k this sums to at most (√2+1)n W_R/7. Absorb it, obtaining W_R=O(Y). Interchange sides for W_L.

### A weighted bound on nonspecial entries at stops

For the right stops j put k_j=2^depth(j). We claim

    Σ_{right stops j} (1/√k_j) Σ_{small nonspecial i} |M_ij|
        = O(n(X+W)).                                            (11)

For any row of A that is not tight use Cauchy–Schwarz, Σ_j 1/k_j≤1 from disjointness and ‖d‖≤√2 h≤1000√2 δ. For a tight row i of size s, keep just nonspecial entries with d_j≠0. Write N=N_j(S) for this row S. Let r_j be the squared sum of nonspecial determinants in the subtree of j, including j. Let q_j count the labels there outside all special pairs of i. Then

    N ≤ 2r_j+q_j.                                               (12)

Here is the argument from desk 3071, “How a nonzero root determinant constrains m and r”, applied locally. Contract the special pairs in the subtree. Each becomes a leaf of counts (1,1). In any subtree with unequal total counts of the two kinds, the squared sum of the remaining determinants is at least the number of contracted pairs below it. Induct from leaves. If both children have unequal counts, add their bounds. If one has equal counts (b,b), the parent determinant has magnitude at least b and b bounds that child's pairs. The other child has unequal counts and is covered by induction. At j itself the same argument works since d_j≠0. No special pair crosses this subtree boundary, since a special strict ancestor is impossible when N≥2. This proves (12). As the stops are disjoint, Σ_j r_j≤r and Σ_j q_j≤q.

For N≥s/(2k_j), use |d_j|≤√r_j and (12) to bound |d_j|/√k_j by O((r_j+q_j)/√s). For N<s/(2k_j) with |d_j|≥√(s/k_j), bound it by d_j²/√s. These cases together cost O(δ) for the row by (2),(7).

In the remaining case,

    |d_j|/√k_j ≤ √s/k_j ≤ 2(s/k_j−N)/√s.

Apply (9) again, noting N≥2. For each continuing ancestor v the weights 2^depth(v)/k_j over the chosen descendant stops sum to at most one. Its missed labels in S thus cost O(1/√s) each, regardless of the number of stops. Moreover s>k_j>2^depth(v). For a fixed missed label of v, summing 1/√s over the tight rows on its path costs O(1/√(2^depth(v))) by geometric growth. The total in this case is O(nW). This proves (11).

### Large entries at stops

For a right stop j of size s the absolute sum of its full column is at least 2s/3. Restrict to its labels and color them by its children. At each left split let a,b be the gcds of its two child count vectors and c the gcd of their sum. A nonzero determinant has magnitude at least ab≥a+b−c. For zero determinant the two vectors are multiples of the same primitive vector and c=a+b, including the empty-vector convention gcd(0,0)=0. Telescoping from the leaves of gcd one gives at least s minus the root gcd, which is at most s/3 since the two child sizes of j are unequal. This is the gcd argument of [desk 2784](https://github.com/woud420/left-to-solve-biology/blob/9f35906cbc4da3766d5cabd94e402d9b30d7e635/evidence/tanglegram-maximum-crossing-number/woud420-13/README.md).

Special A entries contribute at most s/2 by disjointness. Multiply the remainder by 1/√k_j and sum over j. The nonspecial small entries give O(nY) by (11) and W=O(Y). The large entries of D are bounded as follows.

* For left i in I, Cauchy–Schwarz over the stops gives at most ρ_i for each i since Σ_j 1/k_j≤1. The total is O(nY) by (8),(10).
* For continuing left i at depth <depth(j), there are fewer than k_j choices for each j. Cauchy–Schwarz gives at most ρ_j per j after weighting. These right stops belong to their side's I, giving O(nY) again.
* For continuing left i at depth f≥depth(j), sum in each row, obtaining at most w_i ρ_i where

      w_i² = Σ_{j right stop, depth(j)≤f} 1/k_j ≤ 1.

  Interchanging sums and applying (10) to the good levels on the left gives

      (1/n) Σ_{continuing i} w_i² b_i
        = O(Σ_{right stops j} (1/k_j)(W+1/√k_j))
        = O(W+U_R).

  Thus (8) bounds this total by O(nY) as well.

Consequently n U_R/6≤O(nY), and the reflected bound holds too. We have W+U=O(Y). Recalling V=W+U+1/√K and Y=X+√(X V), use the arithmetic-geometric mean inequality with a sufficiently small coefficient on V to get V=O(X+1/√K). Substituting back gives Y=O(X+√(X/√K)), proving (6).

### Bounding the block costs from the excess score

Write e=n^(−1/4) and X′=X+1/√K. We prove

    J/n = O(e + √(e X′) + e^(1/4) (X′)^(3/4) + e^(3/4) (X′)^(1/4)).    (13)

By (6),

    W+U = O(X′),       Σ_{i in either I} ρ_i = O(n X′).

The first step is to bound the number of blocks on each side by O(n(e²+eX′)). It suffices to count large vertices since they make the internal vertices after contracting the blocks. There are fewer than K continuing vertices per side. Large splits with both child sizes at least B/4 number at most 4n/B. Indeed vertices of size at least B/4 form a tree with at most 4n/B leaves and these splits are its branching vertices. Both bounds are O(n e²).

Take a remaining large left split i of size s>B whose smaller child size is <B/4, hence <s/4. This split belongs to I. Its full row of M has absolute sum at least 3s/4, by the gcd argument, since the gcd is at most the smaller child size. Special F entries in that row contribute at most s/4, since the pairs for a single i are disjoint and use a label in each child of i. There are at most s−1 nonzero entries in the full row, since they are branching vertices of the opposite tree restricted to these s labels. If ρ_i≥√s/4, count i using Σ_{i∈I}ρ_i, giving O(n X′/√B) such vertices. Otherwise the absolute sum over D is at most √s ρ_i<s/4. The nonspecial F entries must supply at least s/4.

The total absolute mass of all nonspecial F entries is O(√B δ_F). Indeed, in a tight row of F their sum is at most r by integrality, and r≤68 h δ=O(√B δ). In a row that is not tight use Cauchy–Schwarz with at most B−1 nonzero entries to get O(√B h)=O(√B δ). By (4) this counts at most O(n X′/√B) remaining large vertices too. Reflect to finish the block count.

Next use the projected count vectors by opposite blocks also at the large left vertices. If ℓ_i is the smaller child size at such a split i, we have

    D₀(i) = ‖v‖+‖w‖−‖T‖ ≤ 2 ℓ_i^(1/4) ρ_i^(1/2).               (14)

This is the local inequality in desk 2694, “The norm cost at block roots”, independent of the cutoff. Here is a verification. On the opposite color tree, ignore empty colors. Write t for a clade's total count under i and p_t for the fraction from one chosen child of i, indexing by clade. Write p for the overall fraction. The weighted variance of the fractions on the leaves is at most ℓ_i since the fractions are in [0,1]. With leaf counts t_h, we also have

    Σ_h t_h³(p_h−p)² ≤ ρ_i².

Indeed the increment of the variance sum with weights t when splitting a clade with child totals a,b equals the squared determinant divided by ab(a+b). To see the cubic estimate, truncate the variance decomposition at a threshold. For a given threshold τ, first keep the full tree. Stop descending at every clade all of whose leaf weights t_h² are <τ. The variance sum on the resulting leaves bounds the sum of t_h(p_h−p)² over original leaves with t_h²≥τ, as all other terms are nonnegative. Integrating over τ>0, a split contributes its increment times at most the largest t_h² below it, bounded by ab(a+b) since a,b≥1. This proves the estimate. Cauchy–Schwarz now gives ‖v−pT‖²≤√ℓ_i ρ_i. Use the triangle inequality on both child vectors to obtain (14).

The root vector of opposite block sizes has norm at most √(nB). Summing D₀(i) over all large vertices telescopes to the sum of norms at block roots minus that root norm. Also

    (2−√2)√ℓ_i ≤ √|v|+√|w|−√|T|,

so the sum of √ℓ_i is at most an absolute constant times the sum of the square roots of block sizes. By Cauchy–Schwarz and the block count this is O(n(e+√(eX′))). By (14) the contribution from I to the sum of norm differences divided by n is at most

    O(√(X′(e+√(e X′)))).

At a continuing level with l=2^depth(i), the sum of √ℓ_i is at most √(n l). By (8),(10) and W=O(X′),

    (1/n) Σ_{i on this continuing level} ρ_i = O(X′ + √X′ l^(−1/4)).

Thus by (14) and Cauchy–Schwarz the contribution of this level to the sum of norm differences divided by n is

    O(n^(−1/4) (√X′ l^(1/4) + X′^(1/4) l^(1/8))).

This sums geometrically over l≤K≤√n to O(√(e X′) + e^(3/4) X′^(1/4)). Include the root norm term √(B/n)≤e and reflect. Since the potential is O(norm), this proves (13).

### Average error of common counts

Now set H=ceil((t+1)/2), so √(2^t)≤K≤2√(2^t). In the range K≤√n/2 we claim

    X ≥ c₂′/√K                                                  (15)

for some absolute c₂′>0 and all sufficiently large n. Otherwise choose a sequence n→∞ with √K X→0. By (6) we have √K (W+U)→0. The fraction of labels under stops on either side is at most √K U, so at every level through H the good vertices cover a 1−o(1) fraction of the labels.

For two continuing levels r,a the determinant entries have

    Σ_{u,v} |D_uv| = o(n)                                       (16)

uniformly over the depths <H, summing over the continuing vertices u,v on those levels. Indeed if r≥a, use row norms on level r times √(2^a). Taking that level in (8),(10), the sum divided by n is at most

    O(√(2^r)(X + √(X(W+1/√(2^r))))) = o(1).

Reflect when a≥r.

For any opposite vertices u,v let N_uv be their common count. For good levels r,a put p_ra=n/2^(r+a). Define

    E_ra = (1/2^(r+a)) Σ_{u,v} |N_uv − p_ra|,

over all good u,v at those depths. For a continuing left u write

    B(u,v) = N_{u₀v}−N_{u₁v},     B_ra = (1/2^(r+a)) Σ_{u,v} |B(u,v)|,

where u₀,u₁ are its children and the last sum uses continuing u, good v. Set B_Ha=0. We have E_0a=B_r0=0 by goodness. At a step from r to r+1, the two child counts are half the parent count plus or minus B(u,v)/2. Thus

    E_(r+1,a) ≤ (E_ra+B_ra)/2.

For a continuing right v and its child w, if N_uv>0 then

    B(u,w) = (N_uw/N_uv) B(u,v) ± 2 D_uv/N_uv.

For N_uv≥p_ra/4, summing |B| over the two children gives at most |B(u,v)|+16|D_uv|/p_ra. For N_uv<p_ra/4 sum the child magnitudes directly to get at most N_uv≤|N_uv−p_ra|/3. By (16),

    B_(r,a+1) ≤ B_ra/2 + E_ra/6 + o(1),

uniformly. The maximum of the E terms cannot exceed the maximum of the B terms by the first recurrence. By the second their common upper bound is o(1), since 1/2+1/6<1.

Take r,a≤H with r+a=t+1. There are (1−o(1))2^(r+a) good vertex pairs. Every predicted count p_ra is half an odd integer, so every absolute error is at least 1/2. This contradicts E_ra=o(1), proving (15).

### Passing to the maximum

With e=n^(−1/4), note X′≥1/√K≥e. By (13),

    J/n = O(e^(1/4) (X′)^(3/4)).

When the K from (15) is allowed, X′=O(X) there. Therefore J/n≤X/2+O(e) by weighted arithmetic-geometric mean. In the complementary range choose instead the largest dyadic K≤√n/2 for (13). Then 1/√K=O(e), so X′=X+O(e) and again J/n≤X/2+O(e). In this latter range 2^(−t/4)=O(e).

Finally G/(2n)=C+(X−J/n)/2≥C+X/4−O(e). Apply (15) where available and X≥0 elsewhere, then take the minimum over tanglegrams. This gives (1), enlarging A for finitely many small n.

## A negative correction on powers of two

For unrestricted trees the lower bound (1) has the right remainder order. I prove, for all sufficiently large powers n=2^d,

    C n − O(n^(3/4)) ≤ Δ(n) ≤ C n − (2/5) n^(3/4).               (17)

Thus C n−Δ(n) has order n^(3/4) along these sizes. The first inequality follows from (1). For the second I use binary prefix matchings with small exact sign averages, orthogonal rows near the middle and a more precise random bound in between. The signs in distinct blocks can be chosen independently.

### A random block bound

For m≤b powers of two use a random m by b matrix of independent fair signs. The optimized score against any fixed row signs has the law of √m times the sum of b independent copies of |S_m|/√m, where S_m sums m fair signs. Write

    g_m = H_m/√m,      H_m = E|S_m|,      M_m(λ) = E exp(λ |S_m|/√m).

Taking the exponential of the maximum over all row signs, bounding by a sum and applying Jensen shows that some block has maximum at most b√m times

    (log M_m(λ) + (m/b) log 2) / λ                              (18)

for any λ>0. The simpler upper bound g_m+2√(m/b) always works for the same normalization. Indeed exposing the m signs of |S_m|/√m gives conditional expectation increments symmetric about zero of magnitude at most 1/√m. Thus M_m(λ)≤exp(λ g_m+λ²/2) by cosh x≤exp(x²/2). Use λ=√(m/b) in (18).

For m even one also has

    M_m(λ) ≤ exp(λ²/2) (1 + g ∫₀^λ exp(−u²/2) du),    g=√(2/π).  (19)

To see this, tilt each sign by exp(t x) with t=λ/√m, so its positive probability becomes p=exp(t)/(2 cosh t). Under this law write f(p)=Pr(S_m>0)−Pr(S_m<0). By symmetry before tilting, M_m(λ)=(cosh t)^m (1+f(p)). The binomial sum gives

    f′(p) = (m/2) binom(m,m/2) (p(1−p))^(m/2−1),

by differentiating the two tails and cancelling adjacent terms. As dp/dλ=2p(1−p)/√m, this gives

    M_m′(λ) = √m tanh(t) M_m(λ) + √m c_m ≤ λ M_m(λ) + g.

Here √m c_m increases to g by desk 2694, (1). Multiply by exp(−λ²/2) and integrate, giving (19).

For 0≤λ≤1/2, (19) implies

    log M_m(λ) ≤ g λ + (1−g²) λ²/2 + 0.0365 λ³ + 0.01 λ⁴.          (20)

Indeed the logarithmic derivative of the parenthesis in (19) is at most

    g(1−λ²/2+λ⁴/8) / (1+g(λ−λ³/6))
    ≤ g−g²λ+3aλ²+4b₀λ³,     a=0.0365, b₀=0.01.

Use the elementary Taylor bounds on the exponential. For the second comparison, after clearing the denominator the difference has coefficients at degrees two through six

    3a−g³+g/2,     4b₀+3ag−g²/6,     4b₀g+g³/6−g/8,     −ag/2,     −2b₀g/3.

The first two are positive. The third exceeds 0.016 and the last two in magnitude are below 0.015 and 0.006 respectively, using 0.79788<g<0.79789. This proves the comparison on the stated interval. Integrate and include λ²/2 for (20).

Writing z=√(m/b) and using λ=15z/8 in (18) shows that, for z≤1/4 and m even, a block exists with score at most b√m times

    g + 0.7105 z + 0.1284 z² + 0.066 z³.                         (21)

Use log 2<0.69315 in the linear coefficient (8/15)log 2+(15/16)(1−g²).

### Summing at the middle depths

Write d=2D+p, p∈{0,1}, N=2^D. For j=1,…,D put

    m=N/2^j,    b=N·2^(j+p−1),    z_j=√(m/b)=2^((1−p)/2−j).

The m by b block and its transpose contribute at most B_m to the deficit G/2, where B_m is the maximum for the chosen block. If p=1 the additional middle square can be Walsh of order N, with maximum at most N√N by orthogonality. Put u_j=B_m/(b√m). We can always ensure u_j≤1 using repeated Walsh columns, since b is a multiple of m. Also u_j≥g_m by averaging over fair row signs. Choose blocks with the best available bounds just proved.

The j-th contribution divided by n is at most u_j/(2√m). Compare with C, whose corresponding term is g_m/(2√m). Multiplying the difference by √N, the total overhead from these paired terms is at most

    (1/2) Σ_{j=1}^D 2^(j/2) (u_j−g_m).

Take h=2−p. For j≤h use u_j≤1. For j>h use (21) at every fixed j as D→∞, since z_j≤1/4 and m tends to infinity. These limiting upper bounds may be summed because u_j−g_m≤2 z_j, giving a summable geometric majorant after the weights. The missing tail of C, over m=N,2N,…, multiplied by √N tends to g/(2(1−1/√2)) by the same sign estimates. The central square, when present, costs at most 1/4 in this normalization.

Consequently liminf of n^(1/4)(C−Δ(n)/n) on each parity is at least

    2^(p/4) [ g/(2(1−1/√2)) − p/4
       − (1−g)/2 Σ_{j=1}^h 2^(j/2)
       − (1/2) Σ_{r=1}^3 a_r 2^((1−p)r/2) 2^((1/2−r)(h+1))/(1−2^(1/2−r)) ],

where (a₁,a₂,a₃)=(0.7105,0.1284,0.066). This exceeds 0.401 for p=0 and 0.414 for p=1. For example, use g≥0.79788, 1.4142135<√2<1.4142136 and 2^(1/4)>1.1892. Before the factor 2^(p/4) and the last subtracted sum the bracket exceeds 1.01702 and 0.96914 respectively. The last sum including its factor 1/2 is below 0.61586 and 0.62013 respectively. This proves (17).

## Dependencies

The program adapts my [desk 2694](https://github.com/woud420/left-to-solve-biology/blob/6ff856d0c12a4df63b891fd092b8f00feaa53e9f/evidence/tanglegram-maximum-crossing-number/woud420-12/run.py), retaining the prefix matching, dual transform, inversion check and compressed output format. The search changed the six shifts at 32 rows and the four seeds at 128 rows. The exact four-row switch and the ternary certificate for a perturbed tensor replace the earlier two block arguments. The sign method and prefix construction build on [Czabarka, Liu and Székely](https://www.combinatorics.org/ojs/index.php/eljc/article/view/v31i1p57), [NickPlaysCrypto, desk 384](https://github.com/NickPlaysCrypto/left-to-solve-biology/tree/8f6548655029f8d2e504127dc35964ed347ac969/evidence/tanglegram-maximum-crossing-number/NickPlaysCrypto-1), [green87945, PR 260](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/260), my [PR 294](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/294) and [desk 2518](https://github.com/woud420/left-to-solve-biology/tree/2553e4850d4fbcd6668f48c57fe8b78b135b2765/evidence/tanglegram-maximum-crossing-number/woud420-9). The Walsh pair argument extends the three-row switch of PR 294 and the random bound sharpens its estimate near the central blocks. The unrestricted lower proof develops the potential, projection and sign methods of my desks 2694, 2784, 3071 and 3130 with the specific inputs linked above. The general upper estimate of desk 3071 also uses [npnelson, PR 291](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/291). Developed with OpenAI Codex. Adapted exposition is shared under [CC BY-SA 4.0](https://creativecommons.org/licenses/by-sa/4.0/).
