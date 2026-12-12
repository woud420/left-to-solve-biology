# Three matches per cell and the sign of the second-order deficit

The exact interval **[37729300,37729300]** certifies the minimum crossing count for a specific tanglegram. Hence **γ(12288) ≥ 37,729,300**. This improves [desk 2518](https://github.com/woud420/left-to-solve-biology/tree/2553e4850d4fbcd6668f48c57fe8b78b135b2765/evidence/tanglegram-maximum-crossing-number/woud420-9) by 40 crossings. The maximum over all tanglegrams of this size remains open.

For growing n, put Δ(n)=binom(n,2)/2−γ(n) and C=(1/2)Σ_{j≥0} c_(2^j)≈1.41234243, where c₁=1 and c_m=binom(m,m/2)/2^m for m even. I prove a separate result for the unrestricted maximum.

* **For n=3·2^t, C n−Δ(n)=Θ(n^(3/4)).** In fact C n−Δ(n)≥(3/20)n^(3/4) for all sufficiently large t.

The sign matters here. The lower bound in [desk 3211](https://github.com/woud420/left-to-solve-biology/tree/cdf880a535ac361c786ef3bfce837506fbdd6f23/evidence/tanglegram-maximum-crossing-number/woud420-17) implies Δ(n)>C n for sufficiently large odd part. For odd part one, desk 3211 proved Δ(n)<C n eventually. Its estimates allow either sign at odd part three. The construction below uses unequal numbers of groups on the two sides and different estimates for the middle and outer blocks.

## Rectangular construction

Use the matching edges as common leaf labels of the two rooted binary trees. For reference orders and a pair of internal splits with child sets A,B on one side and E,F on the other, define the matrix entry

    M[(A,B),(E,F)] = |A∩E| |B∩F| − |A∩F| |B∩E|.

It counts agreements minus crossings for pairs with the given lowest common ancestors. Each pair occurs once. A flip of either split reverses its sign and all flips are independent. Thus for sign vectors x,y indexed by all splits,

    G = max xᵀ M y = binom(n,2) − 2 crt(T).

Consequently Δ(n) is the minimum of G/2 over size-n tanglegrams.

Use a perfect top tree on a groups on the left and another on b groups on the right, with a,b powers of two. At each group branch as (0,(1,2)) into three bundles. A bundle is a perfect binary tree with one match to each opposite group. Thus each cell (i,j) of the a by b group array has three matches. An arbitrary permutation specifies which right bundle receives each left bundle in that cell. Within each bundle choose a bijection between opposite group labels and leaves. These choices are independent.

The possible nonzero entries split into three collections with disjoint row and column sets.

* Top on the left against bundle interiors on the right.
* Top on the right against bundle interiors on the left.
* Middle against middle, where the middle splits are the two joining the bundles in each group.

Indeed all group intersection counts equal three, so top against top vanishes. Against any middle split, every opposite group sees each bundle once, giving proportional counts and zero determinants for opposite top splits. An individual bundle meets an opposite group only once, which kills all remaining entries. Thus the three maxima add.

### Top against bundle interiors

Fix a top tree with A=2^d groups. In each opposite bundle give the leaf for group i a d-bit label w by the following rule. Number bits from one at the left. For k=d−1,…,0 assign

    w_(d−k) = i_(k+1) XOR h_k(prefix_k(i), bundle, prefix_(d−k−1)(w)),

where every h_k is an arbitrary bit table. Given k leading bits of i and d−k leading bits of w, the last supplied bit of w first recovers bit k+1 of i. Earlier bits of w then recover all remaining bits of i. Consequently the matching is bijective in each bundle and every prefix box at depth sum d contains one match.

At depth sums ≥d a box contains at most one match. At sums ≤d−2 all four child counts agree by subdivision. At sum d−1 a box contains two matches, one per child on both sides, with determinant (−1)^h from the corresponding table. Thus these matrices are freely chosen and have disjoint sign variables. For each k the table gives a block of m=2^k rows and n/(2m) columns. A column index concatenates the bundle number and the bundle prefix. A block's optimum is

    max_s Σ_j |Σ_i s_i M_ij|

over all row signs, since column signs optimize separately.

## Computed tanglegram

Run `python3 -I run.py` with NumPy. The first line gives the scores and a compact encoding of the witness. Decode each field ending in 85 by Python's base64.b85decode then zlib.decompress. The two trees L,R are ASCII Newick with leaf labels starting at zero. The matching lists the right partner of each left leaf in order, as unsigned two-byte little-endian integers. The option `--full` prints the trees and matching directly. The last line is the exact interval in either mode.

Here a=32, b=128, n=3ab=12,288. On the left, leaf number b(3i+c)+w is leaf w of bundle c in group i. On the right replace b by a. The strings in WORDS specify the cell permutations as described below. The checker constructs the matching, tests every complementary prefix box, then checks the optimum against an inversion count from the actual matching with optimizing flips.

### Outer scores

The maxima in increasing order of m are

    left top     6144, 3072, 2304, 1680, 1224
    right top    6144, 3072, 2304, 1680, 1224, 936, 768.

Bit i of a column mask indicates a negative entry at row i. For m≤8 cycle through all masks up to negation, and check all row signs.

For m=16,32 use the Walsh matrix H_m with H_m[i,j]=(−1)^(i·j), where the dot product is on binary expansions. Add by XOR to each Walsh column an element of the span of the first three generators for 16, or the first generator for 32, then one of 0 or the last two generators. Use all these combinations. The code uses the integers in GENERATORS.

Include negatives to obtain a set S of distinct signed columns. Test all XOR translations in S for preserving S. This recovers the whole translation group since S contains zero. The translations also act on row masks preserving the objective. Indeed they permute the columns up to sign and the dot products enter by absolute value. Fix row bits to zero successively whenever possible by a translation in the current subgroup, then restrict the subgroup to translations fixing that bit. All masks thus have representatives on the free bits. The program exhausts these representatives, on 8 and 25 free bits respectively, adding signed partial sums from two halves of the free coordinates. Signed 8-bit arithmetic suffices for the partial sums and dot products, of absolute value ≤32. The summed magnitudes are at most 6144 and use signed 16-bit arithmetic.

For m=64 form the tensor product of the first eight rows of a sign matrix H of order 12 with the Walsh matrix H₈. In H the initial row and column are all +1. Indexing the remainder by residues i,j modulo 11, take +1 for j−i a nonzero square modulo 11 and −1 elsewhere. The checker verifies orthogonality. Walsh rows are orthogonal by cancellation in a differing bit. Thus the 64 rows have squared norm 96 and are orthogonal. By Cauchy–Schwarz the maximum is at most 96√64=768. Take the sign of row (i,u) to be H₈[i,u]. Summation over u makes the dot product with column (j,t) equal to 8H[t,j], attaining the bound.

### Rectangular middle certificate

Write j=32h+u with 0≤h<4. In cell (i,j) the digit at index i XOR u of string h in WORDS specifies the lexicographic permutation of (0,1,2), numbered from zero. The 2 by 2 comparison matrix V_h(i XOR u) is evaluated by comparing all three unordered pairs of bundles. In both directions index the root before the other split.

For each Walsh character χ_r(i)=(−1)^(r·i) on five bits put

    T_hr = Σ_t χ_r(t) V_h(t).

The vector of blocks χ_r(u)y_h transforms under the middle matrix to blocks χ_r(i) Σ_h T_hr y_h by the substitution t=i XOR u. Thus the orthonormal Walsh basis on each group of 32 indices separates the middle matrix into 32 blocks, each of size 2 by 8.

Take diagonal matrices

    P=diag(46,22),
    Q₀=diag(12,6), Q₁=diag(10,8), Q₂=Q₃=diag(10,6).

For every r the program checks that

    P − Σ_h T_hr Q_h^(−1) T_hrᵀ

is positive semidefinite by exact rational tests of the two diagonal entries and determinant. Completing squares in each y_h gives

    2 xᵀ Σ_h T_hr y_h ≤ xᵀ P x + Σ_h y_hᵀ Q_h y_h.

Sum over the Walsh coordinates and use orthonormality. For sign vectors in the original coordinates the bound on twice the optimum is 32 times the sum of all five traces, i.e. 2·32·68. The row sums of the middle matrix are the two diagonal entries of P repeated 32 times. The column sums in each part are the diagonals of the corresponding Q_h repeated 32 times. These are checked at r=0, so all ones attain 2176.

The sum of the middle and outer optima is 32728, giving the claimed 37,729,300 crossings. As an independent local check I decoded the two trees, rebuilt all nonzero determinants from the matching, repeated the outer enumeration with reversed pivot order and a Gray code, and tested the 10 by 10 middle quadratic forms by rational elimination.
## Three times a power of two

I prove, for all sufficiently large n=3·2^t,

    (3/20) n^(3/4) ≤ C n − Δ(n) ≤ O(n^(3/4)).                        (1)

The right inequality follows immediately from [desk 3211, (1)](https://github.com/woud420/left-to-solve-biology/blob/cdf880a535ac361c786ef3bfce837506fbdd6f23/evidence/tanglegram-maximum-crossing-number/woud420-17/README.md), which gives Δ(n)≥C n−O(n^(3/4)) for every n. Its (17) determined the negative sign of Δ(n)−C n at powers of two. The sign at odd part three requires an extra comparison matrix for the triples. I use a rectangular layout so that only the smaller side of this matrix needs a union bound.

Take k=16 if t is even and k=32 otherwise. Write n=3 k a². Thus a is a power of two tending to infinity, and the group counts in the construction above are a and k a. First estimate the two collections of top blocks, then the middle.

### Top blocks in the rectangle

For either group count A∈{a,k a} set x=n/A². Each depth gives a block with

    m=A/2^j,   b=n/(2m),   z_j=√(m/b)=√(2/x)·2^(−j),   1≤j≤log₂ A.

Let u be the least possible maximum for this m by b sign block, divided by b√m. For a sum S_m of m fair independent signs put g_m=E|S_m|/√m=√m c_m and g=√(2/π). We use

    g_m ≤ u ≤ g_m + 2z_j,
    u ≤ g + Σ_{r=1}^3 d_r z_j^r     when m is even and z_j≤1/4,
    (d₁,d₂,d₃)=(0.7105,0.1284,0.066).                               (2)

The lower bound is obtained by averaging the row signs. The two upper bounds are the random block bounds just after (18) and in (21) of desk 3211. To clarify the non-dyadic b, for fixed row signs in an independent random sign matrix, the optimized score is distributed as a sum of b independent copies of |S_m|. Exponentiating and summing over row choices, then taking logs and applying Jensen, gives

    u ≤ (log M_m(λ) + z_j² log 2)/λ,    M_m(λ)=E exp(λ|S_m|/√m).

The bounds in that proof on M_m use only m, with λ=z_j for the first bound and λ=15z_j/8 for the second. Thus b can be any positive integer. Also g_m→g by the central binomial estimate.

For the first h levels use instead u≤max(1,z_j), where h=0 on the side A=a, h=3 for A=16a with k=16, and h=4 for A=32a with k=32. Indeed the aspect ratios b/m are

* 3/8, 3/2, 6 for the first three levels at A=16a
* 3/16, 3/4, 3, 12 for the first four at A=32a.

For b<m use b columns of the order m Walsh matrix. By orthogonality the vector of b column dot products has Euclidean norm at most m, so its 1-norm is at most m√b. For b an integer multiple of m use repeated Walsh blocks, with row orthogonality giving a bound b√m. For b=3m/2, take m rows from the order b sign matrix with orthogonal rows obtained by tensoring the order 12 matrix above with the Walsh matrix of order m/8. Here m≥8 once t is large. The same b√m estimate applies.

Write

    W(x,h) = (1/2) Σ_{j=1}^h 2^(j/2) (max(1,z_j)−g),
    V(x,h) = (1/2) Σ_{r=1}^3 d_r (2/x)^(r/2)
                     · 2^((1/2−r)(h+1)) / (1−2^(1/2−r)),
    S(x,h) = g/(2−√2) − W(x,h) − V(x,h).

The sum of the top block maxima on this side, divided by n, is at most

    C − (S(x,h)+o(1))/√A.                                            (3)

Indeed the term of each block is u/(2√m), compared with g_m/(2√m) in C. On multiplying by √A, the overhead is 2^(j/2)(u−g_m)/2. For any fixed j>h, z_j≤1/4 and m tends to infinity through even values. The limiting upper bounds sum to V by (2). The sum over j≤h is bounded in the limit by W. This summation of bounds on the limsup is valid since (2) bounds all the overheads by 2^(j/2) z_j, a summable geometric sequence. The omitted tail of C at m=A,2A,…, multiplied by √A, tends to g/(2−√2) by the same geometric comparison, proving (3).

### The triple permutations

Choose independent uniform permutations of the three bundles in all cells. Fix all 2a left middle signs. In a single cell they prescribe an order of the three left bundles, mapped by the permutation to a uniform order of the three right bundles. In this order, the signed comparison against the right root takes values X=−2,0,2 uniformly according to the position of the singleton. The comparison against the other right split is a fair sign Y specifying the relative order of the remaining two bundles. These two variables are independent. Each right group can choose its two signs for a score

    |Σ X| + |Σ Y|,

with a independent terms in each sum, independently across the k a groups.

For λ>0 put L(λ)=λ²/2+log(1+g λ). Desk 3211, (19) gives log M_m(λ)≤L(λ) for even m, by bounding its integral by λ. This applies to the Y sum at m=a. For the X sum condition on the number K of nonzero terms, with binomial law of parameters a,2/3. The sum given K has law 2S_K. If K is odd, add one independent fair sign to S_K, increasing the exponential moment of its absolute value by convexity. Setting K′ to the least even integer ≥K, one gets

    E exp(λ|Σ X|/√a) ≤ E exp(L(2λ√(K′/a))) → exp(L(λ√(8/3))).

For K=0 use L(0)=0. The limit holds by bounded continuity since K′/a→2/3 in probability by the binomial variance.

There are 4^a left sign choices. The exponential moment of the maximum at scale λ/√a is at most the sum of these 4^a moment bounds, each a product over the k a independent right groups. Hence some middle matrix has maximum at most

    k a^(3/2) (U_k+o(1)),
    U_k = (L(λ)+L(λ√(8/3))+(2/k)log 2)/λ.                           (4)

This follows, for example, by taking logs and applying Jensen. The permutations do not constrain any of the top sign tables, so we can realize (3) and (4) simultaneously.

### Combining the bounds

Write S_L=S(3k,0) and S_R=S(3/k,h) with h=3 or 4 as above. Adding the three contributions to G, dividing by two, and using that Δ(n) is the minimum of G/2 gives

    (C n−Δ(n))/n^(3/4)
      ≥ k^(1/4) [3(S_L+S_R/√k)−U_k] / (2·3^(3/4)) + o(1).

Here are loose numerical bounds at λ=1/4.

    k     S_L >     S_R >     3(S_L+S_R/√k) >     U_k <
    16    1.1854   −0.7248        3.0125         2.6604
    32    1.2374   −1.7565        2.7806         2.4871

For reproduction, use 0.79788<g<0.79789, log 2<0.69315 and bound √2 and √3 between the seven-place truncations 1.4142135 and 1.7320508 and their successors. To upper bound log(1+s) in L, use the alternating series through s^11/11. For x=48,3/16,96,3/32 respectively the V terms are below 0.17660,1.00826,0.12456,1.00273 and the W terms are at most 0,1.07849,0,2.11572. Since 2^(1/4)>1.1892 and 3^(3/4)<2.280, both displayed coefficients exceed 0.153. This proves (1).
## Dependencies and attribution

The checker adapts [my desk 2518, woud420-9](https://github.com/woud420/left-to-solve-biology/blob/2553e4850d4fbcd6668f48c57fe8b78b135b2765/evidence/tanglegram-maximum-crossing-number/woud420-9/run.py). It retains the three-bundle layout, binary prefix tables, XOR reduction and inversion check. The aspect ratio, 16- and 32-row masks, 64-row tensor, four middle permutation strings and rectangular spectral test change the certificate. The upper proof uses the moment estimates from [my desk 3211, woud420-17](https://github.com/woud420/left-to-solve-biology/blob/cdf880a535ac361c786ef3bfce837506fbdd6f23/evidence/tanglegram-maximum-crossing-number/woud420-17/README.md), which also supplies the unrestricted lower theorem. The new estimate conditions on the triple permutations and combines the resulting cost with separate outer sums at two aspect ratios.

The comparison and prefix methods build on [Czabarka, Liu and Székely](https://www.combinatorics.org/ojs/index.php/eljc/article/view/v31i1p57), [NickPlaysCrypto, desk 384](https://github.com/NickPlaysCrypto/left-to-solve-biology/tree/8f6548655029f8d2e504127dc35964ed347ac969/evidence/tanglegram-maximum-crossing-number/NickPlaysCrypto-1), [green87945, PR 260](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/260) and [my PR 294, desk 2352](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/294). The all-size bound of desk 2518 also uses [npnelson, PR 291](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/291). Developed with OpenAI Codex. Adapted exposition shared under [CC BY-SA 4.0](https://creativecommons.org/licenses/by-sa/4.0/).
