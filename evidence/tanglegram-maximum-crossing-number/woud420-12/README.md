# An exact 131,072-leaf example and the sharp liminf of the crossing deficit

**Certified computation.** The two perfect binary trees and matching emitted by `run.py` have minimum crossing number **4,294,755,480**. In particular γ(131072) is at least this large. The singleton interval concerns this specific tanglegram.

**Separate mathematical result.** Write Δ(n) = binom(n,2)/2 − γ(n). Let

    c₁ = 1,    c_m = binom(m,m/2) / 2^m   for positive even m,
    C = (1/2) Σ_{j≥0} c_(2^j) ≈ 1.41234243.

For unrestricted binary trees and matchings I obtain

    Δ(n) ≥ C n − O(n^(9/10)).
    liminf_{n→∞} Δ(n)/n = lim_{d→∞} Δ(2^d)/2^d = C.

Thus the asymptotic constant known within the binary prefix family in [PR 294](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/294) is sharp for the unrestricted liminf. I leave open whether the same limit holds along all integers.

The finite calculation and the proof of the liminf are independent after the signing identity. The main new step for the latter is a potential on the color counts of a subtree. Its loss at each binary split is covered by the expected absolute signed determinant sum against a tree on the colors. To keep the sharp constant, we treat pairs of opposite unit counts separately in both the variance and sign estimates.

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

    65536, 32768, 24576, 17920, 12880, 9368, 7808, 6144, 4096

For m ≤ 8 we cycle through all masks up to negation and test all row signs. The larger calculations use the binary Walsh matrix H of the relevant order, with H[i,j] = (−1)^(i·j) for binary dot product. Its columns are orthogonal by summing over a differing bit.

**16 and 32 rows.** Construct a binary subspace U of column masks which includes the all-ones vector. Use all elements with bit 0 clear as columns. For 16 rows use the dimension-13 kernel of the three equations given by Walsh masks 1, 2, 4. For 32 rows use the dimension-12 span of the all-ones vector, the five linear Walsh masks and the six masks in SHIFTS. The program checks ranks and closure under complement.

For a mask z let f(z) = |m − 2 wt(z)|. The objective at row mask x is half the sum of f(x+y) over y in U, since f is invariant under complementation. With V the binary orthogonal complement of U it equals

    (1/(2|V|)) Σ_{z in V} (−1)^(x·z) K_(wt(z)),
    K_r = Σ_{i=0}^r Σ_{j=0}^{m−r} (−1)^i binom(r,i) binom(m−r,j) |m−2(i+j)|.

Indeed K_r is the sum of f(w)(−1)^(w·z) over all w, split by weights on and off the support of z. Summing the characters over V gives |V| for x+w in U and zero otherwise, by pairing with a character of opposite sign in the latter case.

The routine `dual` performs binary elimination and returns a basis of the kernel with an identity matrix on the free coordinates. Enumerating V in binary basis order, the repeated sum and difference operations of `transform` perform the character sum one bit at a time. Every output index is attainable by setting the free coordinates of x to those index bits. This takes at most 2^20 outputs and yields both the exact maximum and an attaining mask.

**64 rows.** Use eight copies of H paired with H having rows 0, 1, 2 reversed. The following is the order-64 case of the three-row argument of [PR 294](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/294). For signs f put W = Hᵀ f. Orthogonality gives

    Σ W_j² = 64²,
    Σ (|W_j|−8)² = 16 (512−‖W‖₁).

With an odd number of negatives each W_j is 2 modulo 4, so the loss from 512 is at least 16. For an even number, every W_j is divisible by 4. We show that the loss is zero or at least 32. As a multilinear polynomial in six binary variables,

    W(y) = Σ_x f_x Π_{i:x_i=1} (1−2y_i).

A coefficient of degree j<6 is divisible by 2^(j+1), since its defining sum contains an even number of signs. The top coefficient is divisible by 64. If some W_j is indivisible by 8, then W/4 modulo two is a nonzero polynomial of degree at most one. Its coefficients are integral before reduction by taking differences of values on the cube. On at least 32 inputs, the deviation from magnitude 8 is at least 4. If all W_j are divisible by 8 but the spectrum is nonflat, then 1+W/8 modulo two is a nonzero polynomial of degree at most two. Indeed all magnitudes at least 8 would force equality by the square sum. On at least 16 inputs the deviation is at least 8. Both support bounds follow by fixing all variables outside a highest-degree monomial arbitrarily, leaving that monomial present. In either case the loss is at least 32.

Of the two sign vectors differing in three positions, one has odd parity. If the even spectrum is nonflat the combined loss is at least 48. If it is flat, every coefficient changes by at most six, retaining its sign. The new absolute sum is then the scalar product with the old W/8, namely 8(64−6) by orthogonality. Thus the paired score is at most 976 and flat spectra attain it.

**128 rows.** For each of the four 32-bit strings in SEEDS expand each symbol of sign s to s,s,s,−s. From each resulting vector v take all 128 columns with entries v[i XOR j] as j varies. Its sum is 12. The matrix of its translates acts on Walsh column h by the eigenvalue (Hᵀv)_h, by changing the index of summation. Thus for the concatenated matrix A the eigenvalues of AAᵀ are the sums over the four seeds of the squared Walsh coefficients. The program checks that the largest is 576. Cauchy–Schwarz gives B(A) ≤ √(512 · 576 · 128) = 6144. All positive row signs attain this.

**256 rows.** Use H. Orthogonality and Cauchy–Schwarz give B(H) ≤ 256 · 16. For both this order and 64, split an index into two equal bit strings u,v and take signs (−1)^(u·v). Summing first over v against any Walsh column leaves one term of magnitude √m. This supplies the required flat spectra.

### End-to-end verification

The checker evaluates every claimed maximizing row vector directly against its columns. The sum of the block maxima, counting every block twice except the last, is 358096. The checker constructs the matching, verifies all the depth-sum-d boxes, and places each leaf by traversing the bits and applying the selected flips on both sides. It counts inversions with a binary indexed tree, processing from right to left and summing the number of smaller ranks already encountered. This independently checks attainability in the emitted matching. The inversion count agrees with (binom(n,2)−358096)/2 = 4294755480. There is no sampling or rounding error in the interval.

## Sign estimates for the asymptotic theorem

Write ‖·‖ for Euclidean norm. For a finite real vector d put h(d) = E |Σ d_i ε_i| with independent fair signs. We use the p=1 case of [Szarek's sharp Khintchine bound](https://arxiv.org/pdf/2109.03946#page=3),

    h(d) ≥ ‖d‖/√2.

For completeness, expand f(ε) = |Σ d_i ε_i| in the orthonormal basis of products of subsets of the signs. This is a basis by independence and the dimension 2^m on m signs. The sum of squared coefficients for nonempty subsets equals Var(f). Odd-degree coefficients vanish by simultaneous negation. Half the difference under flipping coordinate i has magnitude at most |d_i|. Its mean square equals the sum of squared coefficients over subsets containing i. Hence 2 Var(f) ≤ Σ d_i² = E f², giving the bound.

Let S_m be a sum of m independent fair signs and H_m = E |S_m|. Adding a sign increases this mean by P(S_m = 0). Thus H₁=1, H_m=m c_m for even m and H_m=H_(m+1) for odd m, by the recurrence c_(m+2)/c_m = (m+1)/(m+2) at positive even m.

Write g=√(2/π). For positive even m we use

    √m c_m ↑ g,     H_m ≥ g √(m−1/2),     c_m ≥ g / √(m+3/5).           (1)

Indeed the integrals of cos(t)^j from 0 to π/2 at j = m−1, m, m+1 are 1/(m c_m), (π/2)c_m, 1/((m+1)c_m) by integration by parts. Their ordering gives the limit of √m c_m. Using the recurrence, m c_m² increases, while m² c_m²/(m−1/2) and (m+3/5)c_m² decrease to g². This proves (1).

### A refinement when unit coefficients are numerous

Suppose a signed sum consists of S_m plus an independent sum X of signs with integer coefficients, and write r = E X². For 1 ≤ r ≤ m we claim

    E |S_m + X| ≥ g √(m+r/2).                                      (2)

If r=1 the sum has m+1 unit signs up to negations, so (1) suffices. Assume r≥2. Independence and integrality give E X⁴ = 3r² − 2 Σ d_i⁴ ≤ 3r²−2r, summing over the coefficients of X.

Let f(x)=E |S_m+x|, p_j=P(S_m=j). For x≥0 integer,

    f(x)−H_m = E (x−|S_m|)_+,

by averaging over the sign of S_m. We give the binomial estimates for both parities.

For m even, the ratio of p_(2j) to p₀ is at least 1−2j²/(m+2) for j≥0. Indeed up to the last nonzero probability the ratio is a product of factors 1−(2i−1)/(m/2+i) for i=1,…,j. Bound the product below by one minus the sum of the subtracted terms. Outside the range the lower bound is nonpositive. Thus when x=2k,

    f(x)−H_m = 2k p₀ + 4 Σ_{j=1}^{k−1} (k−j) p_(2j)
             ≥ p₀ [x²/2 − x²(x²−4)/(24(m+2))].

Here Σ (k−j)j² = k²(k²−1)/12. For odd x the value of f is the average at the two adjacent even integers, since the possible breakpoints are even. Averaging the polynomial bound gives a common lower bound for all integers x,

    f(x)−H_m ≥ p₀ [x²/2 − (x⁴+2x²)/(24(m+2))].

Taking expectations and using H_m=m p₀ yields

    E f(X) ≥ c_m [m + r/2 − r²/(8(m+2))].

For m odd, p_(2j+1)/p₁ ≥ 1−2j(j+1)/(m+3) for j≥0, by the same product argument with factors 1−2i/((m+1)/2+i). When x=2k+1,

    f(x)−H_m = 4 Σ_{j=0}^{k−1} (k−j) p_(2j+1)
             ≥ p₁ [(x²−1)/2 − (x²−1)(x²−9)/(24(m+3))].

Here Σ (k−j)j(j+1) = k(k+1)(k−1)(k+2)/12. Averaging at adjacent odd integers gives the lower bound p₁[x²/2 − x²(x²−4)/(24(m+3))] for even x. Thus for all integers x,

    f(x)−H_m ≥ p₁ [(x²−1)/2 − x⁴/(24(m+3))].

Now p₁ = c_(m+1), H_m=(m+1)p₁, so

    E f(X) ≥ c_(m+1) [m + 1/2 + r/2 − r²/(8(m+3))].

In both cases let e be the least even integer ≥ m, and put A=m+r/2. The bracket obtained is A+(e−m)/2−r²/(8(e+2)). Its square is at least

    A [A + e−m − r²/(4(e+2))] ≥ A (e+3/5),

since r/2−r²/(4(e+2)) ≥ r/2−r²/(4(r+2)) ≥ 3/4 for r≥2. Both brackets are positive. Apply (1) at e to finish (2).

## The potential on a subtree

For dyadic m=1,2,4,… define

    Q_m = (m/2) Σ_{i≥0} c_(m 2^i),     2Q_m−Q_(2m) = H_m,     Q₁=C.

We want a potential taking value Q_m on an indicator vector on m colors, so its loss on joining two disjoint such supports is precisely H_m. The following extension allows arbitrary repeated colors.

For x≥1 define φ by linear interpolation of the points

    (√m, Q_m/√m),    m=2,4,8,…

extending the first line down to x=1. The intercept of the line from √m to √(2m) is

    a_m = H_m / ((2−√2)√m).

These intercepts increase from a₂=(1+√2)/2 to a_∞=g/(2−√2) by (1). The slopes therefore decrease. The function is concave and increasing, with limit a_∞. Indeed Q_m/√m is half the sum of 2^(−i/2) √(m 2^i) c_(m 2^i), whose terms increase to the corresponding multiples of g.

For any nonzero nonnegative count vector v, put |v|=Σ v_i. Say v is pure if it occupies one color, mixed otherwise. Define

    P(v) = ‖v‖ φ(|v|/‖v‖) + b |v| 1_{v pure},
    b = C−φ(1) = (1−1/√2)/2.

The last identity follows from Q₂=2C−1 and the first intercept. Thus P(v)=C |v| on pure vectors and P(v) ≤ (a_∞+b)‖v‖ always. For nonzero v,w put D=‖v‖+‖w‖−‖v+w‖. If v+w is mixed and the ratio |v+w|/‖v+w‖ lies on the segment with intercept a_m, then

    P(v)+P(w)−P(v+w) ≤ a_m D + b (total mass of pure members of v,w).     (3)

In fact the same line bounds φ from above everywhere by concavity. The terms in |v|, |w| from its slope cancel by additivity.

We will also use the sharper bound for disjoint unit supports of the same arbitrary size j≥2. In that case

    P(v)+P(w)−P(v+w) = √j [2φ(√j)−√2 φ(√(2j))] ≤ H_j.                  (4)

To see this, 2φ(x)−√2 φ(√2 x) interpolates H_m/√m at x=√m for dyadic m≥2. The sequence H_m/√m at all even m is concave in √m, since the successive slopes are

    c_m / (√(m+2) (√m+√(m+2))),

by the binomial recurrence, and decrease with m. Its dyadic chords are therefore lower bounds at all even j. For odd j≥3 use H_j=H_(j+1) and monotonicity of the interpolant.

## The local inequality for tree determinants

Consider a rooted binary tree with colors as leaves. Attach nonnegative integer counts v_i,w_i to each color, with both vectors nonzero. For sets of colors let v(A), w(A) be the totals. At each internal vertex j with child sets A,B take

    d_j = v(A) w(B) − v(B) w(A).

We claim the following holds with no restriction on the multiplicities or the shape of the tree.

    h(d) ≥ P(v)+P(w)−P(v+w).                                      (5)

### Pure inputs

If v+w is pure both sides vanish. For distinct pure colors of masses l and r, h(d)=lr ≥ (l+r)/2 and D ≤ (1−1/√2)(l+r). Apply (3) with the first line since the parent has at most two colors. The coefficients give a₂(1−1/√2)+b=1/2.

Suppose only v is pure, with mass l on color i. The nonzero determinants occur on the path from i to the root. Their magnitudes are l times the counts of w in the sibling subtrees. Let k be the sum of these counts. We have h(d) ≥ l H_k since splitting a positive integer coefficient into two smaller positive coefficients with independent signs cannot increase this mean. Indeed, conditional on the other signs, half the time the symmetric spread of the two equal-sign outcomes is replaced by a smaller symmetric spread. This decreases the convex average. Also h(d) dominates each coefficient magnitude by convexity.

If k≥5 then h(d) ≥ 15l/8, and if any sibling count is at least two then h(d) ≥ 2l. In both cases (3) suffices since D≤l and a_∞+b<15/8. Otherwise there are k=1,2,3 or 4 other colors each of weight one. The ratio D/l is maximized at l=1 by convexity of ‖w+l e_i‖ in l. It decreases as w_i increases since √(x²+k) has increasing derivative. Thus

    D/l ≤ 1 + √k − √(k+1).

For k≤2 the parent has at most three colors, so (3) uses a₂ and a₂(1+√2−√3)+b < 1 = H_k. For k=3,4 use a_∞(3−√5)+b < 3/2 = H_k. This proves (5) in all pure cases, including a pure w by symmetry.

### Weighted variance on the color tree

Henceforth both inputs are mixed. Remove zero-total leaves and suppress unary vertices, which only discards zero determinants. Put

    t_i=v_i+w_i,    p_i=v_i/t_i,    p=|v|/|t|.

At an internal vertex j with child totals L,R of t, their averages of p_i with weights t_i differ by d_j/(LR). Let Z_j be the vector equal on each child to its average minus the vertex average, and zero elsewhere. The Z_j are orthogonal with weights t_i. Disjoint subtrees give disjoint supports, while an ancestor difference is constant over a descendant, whose weighted sum is zero. Telescoping along a path gives Σ_j Z_j(i)=p_i−p. Also

    Σ_i t_i Z_j(i)² = d_j²/(LR(L+R)).

Consequently for any nonnegative weights b_i on the leaves we have

    Σ_i t_i b_i (p_i−p)² ≤ Σ_j max_{i below j} b_i · d_j²/(LR(L+R)).    (6)

Indeed for each threshold λ≥0 keep only vertices j with some descendant satisfying b_i>λ. On leaves above this threshold all the terms defining p_i−p are retained. Bound their weighted sum of squares by the sum over all leaves for the retained terms and use orthogonality. Integrating over λ proves (6). This proof also applies to contracted subtrees treated as leaves, using their totals and averages.

### Removing small subtrees

Call a vertex special if L=R=1 and the determinant is nonzero. Its leaves have opposite unit counts and |d_j|=1. Let m count such pairs and let r be the sum of squares of all remaining determinants, so ‖d‖²=m+r. We prove

    r ≥ 4 [‖v−pt‖² − m/2 + 2m(p−1/2)²].                         (7)

First contract every internal subtree of total weight two. Consider the sum Σ t_i²(p_i−p)² on the resulting leaves. Contracting a special pair subtracts 1/2 and adds 2(p−1/2)². Contracting a pair of unit leaves with equal p_i can only increase this sum. Hence the resulting sum is at least the bracket in (7).

Next contract every remaining internal subtree of total weight three. Its children are leaves of weights one and two. Order them this way and write d for the determinant there and u for the vertex average minus p. The two child averages minus p are u+d/3 and u−d/6. The contribution to four times the preceding sum satisfies

    4 [(u+d/3)² + 4(u−d/6)²] ≤ d² + 36u²,

since the difference is (4u+d/3)². This pays for the contraction with the determinant there plus four times the corresponding contribution for the new leaf.

In the remaining tree all internal vertices have L+R≥4, so LR(L+R) ≥ 4t_i for every descendant leaf. Apply (6) with b_i=4t_i. The remaining squared determinants cover four times the final sum. Adding back the determinants used in the second contraction proves (7).

### Converting variance to the loss in Euclidean norm

Let T=‖t‖, α=⟨v,t⟩/T², R₀=‖v−αt‖ and u=(2α−1)². If R₀=0 then D=0 and (3) suffices. Otherwise 0<α<1 and R₀² ≤ α(1−α) T² by ⟨v,w⟩≥0. The m special pairs give R₀² ≥ m(1+u)/2. In (7) use ‖v−pt‖²=R₀²+T²(p−α)² and minimize the quadratic in p. This gives

    r ≥ 4R₀²−2m + 2m T² u/(T²+2m) ≥ 4R₀²−2m + m u,

since T²≥2m. In particular r ≥ 3m u.

Put K = D/(2−√2). For z=R₀/T the ratio D/R₀ is

    (√(α²+z²) + √((1−α)²+z²) − 1) / z.

This is a secant slope of a convex function and increases in z. Substituting z=√(α(1−α)) bounds it above by 2/(1+√α+√(1−α)). Therefore

    K² ≤ F(u) R₀² ≤ F(u) (2m + r − m u)/4,
    F(u) = 4(3/2+√2) / (1+√(1+√(1−u)))².

The function F is convex on [0,1], being a decreasing convex function of the concave expression √(1+√(1−u)). It satisfies F(0)=2, F(1)<2.92 and F(1/3)<13/6.

* When r≥m, the chord over [0,1] gives

      K² ≤ (m+r) (2+0.92u)(3−u)/8 < (m+r) π/4.

  Indeed 2m+r−mu ≤ (m+r)(3−u)/2. The quadratic factor divided by eight is below 0.77 by completing the square. Here m+r>0 by R₀>0. Now h(d)≥√((m+r)/2) ≥ g K.
* When 1≤r<m, we have u≤1/3. The chord over [0,1/3] gives F(u)≤2+u/2. Consequently

      K² ≤ (2+u/2)(2m+r−mu)/4 ≤ m + r/2,

  since the linear and quadratic coefficients in u are nonpositive. Use (2) on the m special determinants and the remaining squared mass r to get h(d) ≥ g K.

In either case g K = a_∞ D, sufficient by (3).

### The remaining equality pattern

Suppose r=0. We have m>0 since R₀>0. After contracting the m special pairs every determinant is zero. Thus all resulting leaf ratios equal their root average, which must be 1/2. This follows by descending the tree since a zero determinant makes the two child ratios equal. Apart from the m pairs every remaining original color therefore has v_i=w_i.

If there are no such extra colors, h(d)=H_m and (4) applies since the children are mixed. Otherwise T²≥2m+4. The two squared norms are each (T²+2m)/4. Hence

    K = 2m / ((2−√2)(√(T²+2m)+T)) ≤ m/√(m+1) ≤ √(m−1/2).

Use h(d)=H_m ≥ g √(m−1/2) by (1) and the odd-index identity. Once again (3) suffices, completing (5).

## From local estimates to the unrestricted asymptotic bound

Assume G ≤ 4n, since C<2 immediately by the geometric bound c_m ≤ 1/√m from Cauchy–Schwarz. Let B=⌊n^(4/5)⌋. An internal vertex is small if it has at most B leaves below it, large otherwise. Partition each tree into maximal subtrees of size at most B, admitting single leaves. Call these its blocks. The internal vertices inside the blocks are the small vertices.

Consider the rectangle of the signed matrix with small left rows and large right columns. For any left vertex use as colors the blocks on the right, with the two vectors v,w counting the labels in its children by these colors. Contracting the right blocks gives exactly the determinant tree of the local argument, because all large right vertices and their child counts are retained. Thus the norm maximum of this rectangle over signs is at least the sum of h(d) over its rows, by randomizing the right signs and optimizing each left sign separately.

We can **add** this maximum to the analogous one for large left rows and small right columns. The two rectangles use disjoint signs. Choose maximizers independently, then flip all small left signs and large right signs together if needed. The two chosen scores stay unchanged and the other two rectangles change sign. This gives a simultaneous lower bound on G by the sum of the two maxima.

### The norm cost at block roots

For each left block S let t(S) be its vector of counts by right blocks. We show

    Σ_S ‖t(S)‖ = O(n^(9/10)).                              (8)

First count large left vertices. At any split of size s, now take the full row against all right vertices. Each leaf in the first child can be assigned to its first ancestor on the right that also contains some leaf of the second child. At such an ancestor the child containing the assigned leaves is monochromatic after ignoring unrelated labels. The determinant magnitude is at least the number assigned there. Thus the total absolute mass dominates the first child size and by symmetry the second as well. Since entries are integers, the squared row norm is at least s/2. The sign average is at least √s/2. The sum of these averages is at most G. Hence there are O(n/√B) large vertices and also O(n/√B) blocks by contracting each block to a leaf.

For any large left vertex use the projected determinants d against the large right vertices and write l,r for the left child sizes. Taking b_i=t_i² on the full local tree in (6) gives

    Σ t_i³(p_i−p)² ≤ ‖d‖²,

since LR(L+R) ≥ t_i² for every descendant. Also

    Σ t_i(p_i−p)² ≤ min(l,r),

by 0 ≤ p_i ≤ 1 and the formula for a weighted variance. Cauchy–Schwarz and the triangle inequality give

    D(v,w) ≤ 2‖v−pt‖ ≤ 2 min(l,r)^(1/4) ‖d‖^(1/2).

Indeed v=pt+u and w=(1−p)t−u. For the norm bound interpolate the two displayed moment sums to bound Σ t_i²(p_i−p)².

Now Σ ‖d‖ ≤ √2 G over all large left vertices by the sign estimate for the large by large submatrix. Its sign maximum is at most G, as unused rows and columns may take independent fair signs. Also

    (2−√2) √min(l,r) ≤ √l + √r − √(l+r).

Sum over large left vertices to telescope the right hand side to Σ_S √|S|−√n = O(n B^(−1/4)) by the block count and Cauchy–Schwarz. A further Cauchy–Schwarz bound gives Σ_large D = O(n B^(−1/8)). The full vector of right block sizes at the left root has norm at most √(nB). Telescoping the norm defects over the large vertices now proves (8).

### Telescoping the potential

Inside a left block S, inequality (5) bounds the sum of the row sign averages below by C |S| − P(t(S)). Indeed the counts at each parent are the sum for its two children, so the potentials cancel at every internal vertex except the block root. Each leaf contributes C. The same formula holds for a singleton block.

Now P(t(S)) ≤ (a_∞+b) ‖t(S)‖. Summing and using (8) shows that the small left by large right rectangle contributes at least C n − O(n^(9/10)). Add the opposite rectangle to get

    G ≥ 2 C n − O(n^(9/10))

for every tanglegram. This proves the asserted unrestricted lower bound for Δ(n).

## Matching the bound at powers of two

Here is the complementary argument from [PR 294](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/294) for completeness. At n=2^d the prefix construction allows arbitrary sign blocks of m rows and b columns with m b=n/2, transposing to ensure m≤b. Take independent fair entries within a block. For fixed row signs x the mean of ‖Aᵀ x‖₁ is b H_m = m b c_m. Exposing the entries one at a time, the conditional expectation increments are fair signs times magnitudes at most one, since changing one entry changes the objective by at most two. Their conditional exponential moments at λ are bounded by exp(λ²/2), by the series for cosh. Multiplying these bounds and applying Markov's inequality with λ=u/(mb) gives an upper tail exp(−u²/(2mb)). For u=2m√b the union bound over 2^m row signs is less than one. Hence each block can be chosen with

    B(A) ≤ m b c_m + 2 m √b.

Each dyadic m up to √(n/2) occurs at most twice. The mean terms therefore sum to at most 2 C n and the error terms to O(n^(3/4)), by the geometric sum of √(mn/2). This gives Δ(2^d) ≤ C 2^d + O(2^(3d/4)). Together the two bounds prove the liminf and the limit along powers of two.

The displayed approximation to C follows, for example, by summing through M=2^18. Since √m c_m increases and √(m+3/5)c_m decreases, the omitted sum before the factor 1/2 lies between c_M(1+√2) and that value times 1+3/(10M). Summing exactly with denominator 2^M and bounding √2 between 14142135623/10^10 and 14142135624/10^10 gives 1.4123424280 < C < 1.4123424303. The exact series suffices throughout the proof.

## Related work and attribution

The signing and prefix construction build on [Czabarka, Liu and Székely](https://www.combinatorics.org/ojs/index.php/eljc/article/view/v31i1p57) and [NickPlaysCrypto's desk candidate 384](https://github.com/NickPlaysCrypto/left-to-solve-biology/tree/8f6548655029f8d2e504127dc35964ed347ac969/evidence/tanglegram-maximum-crossing-number/NickPlaysCrypto-1). The finite example builds on the Walsh shifts and group symmetries of [green87945, PR 260](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/260), woud420's [PR 294, desk 2352](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/294) and [desk 2518](https://github.com/woud420/left-to-solve-biology/tree/2553e4850d4fbcd6668f48c57fe8b78b135b2765/evidence/tanglegram-maximum-crossing-number/woud420-9). See also the related shifted blocks of atlasruntime in [PR 299](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/299) and [PR 300](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/300). Here we use Fourier sums over binary dual spaces for the two linear-code blocks, and four explicit sets of translates at 128 rows. The order-64 calculation specializes the proof in PR 294.

For the asymptotics, [npnelson, PR 291](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/291) establishes linear order at general n. PR 294 determines the constant within the prefix family. Desk 2518 gives an unrestricted limsup upper bound of 1+C. The projected count perspective here grew out of the signed split calculations of [t-choudhury, PR 130](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/130), [ajghergich, PR 305](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/305) and [woud420, desk 2614](https://github.com/woud420/left-to-solve-biology/tree/5c91239b5eb7deb06f29a03e4cbf91cfe348ac8f/evidence/tanglegram-maximum-crossing-number/woud420-10). The potential, local determinant inequality and unrestricted liminf proof are the new asymptotic argument here.

Developed with OpenAI Codex. The adapted exposition is shared under [CC BY-SA 4.0](https://creativecommons.org/licenses/by-sa/4.0/).
