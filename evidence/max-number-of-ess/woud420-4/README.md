# Strict amplification of quadratic maxima on polytopes

For [max-number-of-ess](https://lefttosolve.com/biology/p/max-number-of-ess) I give a symmetric integer game on **1,764 strategies** with at least N distinct ESSs. The checker computes N exactly from a support list specified below. Its growth rate satisfies

    1.497463824199 < N^(1/1764) < 1.497463824200.

I also prove a general result. If a convex quadratic on a bounded rational polytope described by n inequalities has m ≥ 2 strict local maxima, then **γ > m^(1/n)**. This includes singular quadratic forms and degenerate vertices. In particular the finite construction here gives γ strictly greater than N^(1/1764).

The numerical result uses the 4 by 7 grid from [jaykobdetar's PR 53](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/53), the transportation interpretation in desk notes 1177 and 1268 by keiichisince1986-bot, and the idea of a shared constraint from [my candidate 2347](https://github.com/woud420/left-to-solve-biology/tree/ac8b4ef4657415251d7f0285a2e9361cd7c8b46d/evidence/max-number-of-ess/woud420-3), whose certified rate was below 1.497106982497. The improvement comes from choosing a quadratic reward adapted to the marked rectangle in each grid and allowing a nonzero shared multiplier. Four multiplier values alone give 103,680 exceptional choices compatible with every ordinary grid.

## The game

Use k = 63 ordered blocks of 28 cells indexed locally by 4j+i, with 0 ≤ i < 4, 0 ≤ j < 7. Mark cells with i < 2 and j < 3. The charge of a block is the sum of its marked entries. Let z denote this local 0–1 form.

The matrix M has r = 10k+1 rows, with right side b. Each block contributes seven column sums, each set to 16, and the first three row sums, each set to 28. Write C for these ten local forms. The final row of M is the sum of all block charges and its right side is 4·377+2. Write L = 112k. Summing the column equations gives total mass L.

The symmetric matrix Q is block diagonal. Its quadratic form in one block is

    Σ_j [(7+d_j) Σ_i x_ij² − d_j (x_0j + x_1j)²],

where d_j = 4 in the first three columns and 5 elsewhere. The absolute row sums of Q are at most q = 12. This bounds its Euclidean operator norm. On a column with sum zero,

    (x_0j + x_1j)² = (x_2j + x_3j)² ≤ Σ_i x_ij²

by applying Cauchy–Schwarz to both pairs and averaging. Hence Q is positive definite on ker M. In particular the reward is strictly convex on the slice Mx = b.

Put h = 110r and define

    T = 1 + h²q + 2(2h+1)h²q²L,
    A = L²Q − T (LM − b 1ᵀ)ᵀ (LM − b 1ᵀ).

The program's function `game(i,j)` gives any entry. For a strategy p on the simplex put x = Lp. Its payoff becomes

    xᵀ Q x − T ‖Mx − b‖²,     1ᵀx = L.

## Ordinary and exceptional arrays

An ordinary array v starts with four columns placing 16 on one row each, one column per row. Take any tree on the four rows. For each of its three edges {i,l}, delete the edge temporarily and let a be the size of the component containing i. Make a column placing 4(4−a) on i and 4a on l. Permute the seven columns arbitrarily. The checker verifies the required margins, ten positive entries and charge divisible by four. There are 16 trees and 7! labelings for each. To reduce repetition the program chooses which three columns are marked, checks each of the resulting 560 representatives and restores the 3!4! permutations within the two column groups. All constraints and Q respect these permutations.

For the ten positive cells I, the bipartite incidence graph on row and column nodes is a tree. Indeed each double column subdivides a tree edge and each single column adds a leaf. The square matrix C_I is invertible. A row dependence gives potentials adding to zero across every tree edge with potential zero on the omitted row node, forcing all potentials zero.

For each cell e outside I form the direction D_e that puts one on e, then alternating −1, +1, …, −1 along the unique tree path joining its nodes. Thus CD_e = 0, and the restriction of D_e to I is −C_I⁻¹ C_e. For any local array x put

    a_e(x) = −D_eᵀ Q x,     s_e = z D_e,

using Q's local block. Given an integer μ, solve C_Iᵀπ = (Qx)_I − (μ/2)z_Iᵀ for the ten local dual variables. Direct substitution gives the gap at e

    C_eᵀπ + (μ/2)z_e − (Qx)_e = a_e(x) + (μ/2)s_e.

Use v as an ordinary choice at μ if every such gap is strictly positive.

For each e with s_e > 0, let l be the minimum of v on the negative entries of D_e. For each δ = 2, 6, 10, … strictly below l s_e form the exceptional array

    y = v + (δ/s_e) D_e.

This adds one occupied cell. The program checks s_e ∈ {1,2}, so these are integer arrays of charge 4j+2. Set μ = −2a_e(y)/s_e. The gap at e now vanishes. Keep this choice if the gaps at all the other empty cells are strictly positive. The eleven occupied columns of C augmented with z form an invertible square matrix, since C_I is invertible and the additional row evaluates to s_e ≠ 0 on the sole null direction D_e.

Both tests use doubled integer gaps, so every positive gap is at least 1/2. The program expands the permutations, records supports by 28-bit masks, deduplicates exceptional masks at each charge and verifies that each pair of exceptional mask and charge occurs at only one μ. It finds 176,256 such pairs across 26 values of μ.

## The support list and its count

For fixed μ let V_μ have coefficient at degree j equal to the number of eligible ordinary masks of charge 4j. Similarly W_μ counts eligible exceptional masks of charge 4j+2. Choose any ordered k-tuple with one exceptional and k−1 ordinary masks, all at this μ, with degrees summing to 377. The program's `supports` generates this list lazily. The total count is

    N = k Σ_μ [t^377] W_μ(t) V_μ(t)^(k−1).

There is no overcount even if one exceptional mask admits several charges. The sizes identify the exceptional block. The ordinary masks determine their arrays by invertibility and hence fix the remaining exceptional charge. The exceptional mask and this charge determine its array and μ by augmented invertibility. Thus distinct choices have distinct global supports.

Concatenating each tuple's arrays gives an integer vector u with Mu = b and r positive entries. Let S be its support. Combining the dual variables π in each block and μ/2 on the last row gives

    M_Sᵀ λ = (Q u)_S,      M_eᵀ λ − (Q u)_e ≥ 1/2    (e outside S).

Subscripts on M select columns. The matrix M_S is invertible. Solve all ordinary blocks first, subtract their charges from the shared right side, then solve the augmented exceptional block.

Every minor of C has absolute value at most one. Negate the row-node equations to get a reduced directed incidence matrix. In any square submatrix either a column has at most one nonzero and we expand inductively, or the column sums vanish. Ordinary inverses thus have entries bounded by one. The augmented inverse has entries bounded by eleven by expansion of cofactors along the charge row and integrality of the nonzero determinant. A unit ordinary right side changes its charge by at most ten. Consequently H = M_S⁻¹ has entries bounded by 110 and Euclidean operator norm at most h by the Frobenius bound.

## Uniform rational solution of all face systems

The following calculation also applies to arbitrary rational M, b, Q with the same properties. Suppose cᵀM = 1ᵀ, cᵀb = L > 0, the reference masses on S are at least a > 0, the displayed dual gaps are at least g > 0, and every column of M has norm at most d. Here c selects the column equations, a = 1, g = 1/2 and d = 2 since a column contains at most three ones.

On S write x_S = u_S + H w. The mass constraint becomes cᵀw = 0. Let P be the orthogonal projection onto that hyperplane. Apart from a constant the objective is

    2 λᵀw + wᵀ Hᵀ Q_SS H w − T ‖w‖².

With B = T − h²q > 0, the negative quadratic part has eigenvalues at least B on the hyperplane. More explicitly, for any independent columns F spanning tangent directions in w coordinates, the negative form on these columns has determinant at least B^(number of columns) det(FᵀF) > 0 by orthonormalizing F. This certifies all leading principal minors in any face tangent basis, since the change of variables H is invertible.

The unique stationary solution under the mass constraint is given in exact rational arithmetic by

    w = (T I − P Hᵀ Q_SS H P)⁻¹ P λ,      x_S = u_S + H w.

The same eigenvalue bound proves invertibility and the equation forces cᵀw = 0. Thus p_S = x_S/L solves A_SS p_S = v 1, 1ᵀp_S = 1, with v = p_Sᵀ A_SS p_S. Since λ = Hᵀ (Qu)_S and ‖u‖ ≤ L, the displacement satisfies

    ‖x − u‖ ≤ h²qL/B = D.

For e outside S, add one unit at e and subtract H M_e on S. This preserves M and total mass. The derivative in x coordinates equals

    −2 [M_eᵀ Hᵀ (Qx)_S − (Qx)_e].

The bracket changes from its reference value by at most (dh+1)qD. The program checks the integer inequality B > 2(2h+1)h²q²L, giving D < 1 and (dh+1)qD < 1/2. Thus all active coordinates remain positive and the derivative is strictly negative. Because the active payoffs agree and the subtracted vector sums to one, each inactive payoff is strictly below v.

These conditions imply strict local maximality. In a small feasible displacement split off the part that moves mass t from one fixed active cell to the inactive cells. That part has norm at most 2t. Its strictly negative linear term for t > 0 dominates all quadratic terms involving it near the stationary point. The remaining part is tangent to the face and its quadratic form is strictly negative when nonzero. The same calculation works in the general setting above by choosing T large enough for D < a and (dh+1)qD < g.

## A general amplification theorem

**Theorem.** Let a bounded rational polytope given by n inequalities carry a convex rational quadratic with m ≥ 2 distinct strict local maxima. Then for some constant c₀ > 0 and every sufficiently large k,

    U_(kn) ≥ c₀ √k m^k.

Consequently γ > m^(1/n).

**Reduction to a simple slice.** Work in affine coordinates with the inequalities Gx ≤ b. Increase the right sides by arbitrarily small positive rational amounts, avoiding the finitely many proper linear subspaces where any dimension-plus-one boundary hyperplanes could meet. The new polytope has interior, stays bounded by its unchanged recession cone and is simple. Add an arbitrarily small positive rational multiple of ‖x‖² to the objective to make it strictly convex. The m strict maxima persist in the sense of at least one local maximum in each of m disjoint small balls. Indeed choose balls around them having strictly smaller values on their feasible boundaries. The same separation from the value at each original center holds for sufficiently small perturbations by compactness of the spheres, since the centers remain feasible. Maximization over each closed ball then gives a local maximum. Strict convexity forces any local maximum to be a vertex and to have strictly negative directional derivative along every nonzero feasible ray at that vertex. Such a maximum is strict.

Use nonnegative slack variables b−Gx. Boundedness gives G full column rank, so the slack map is injective and its image is an affine slice Cu = b₀, u ≥ 0, with C rational of full row rank s. Each vertex has exactly s positive slacks by simplicity and the generic perturbation. The corresponding square matrix of columns is invertible, since a null direction on positive entries would contradict extremality.

After positive rational diagonal scaling of the slacks we may take 1ᵀ in the row span of C. Indeed zero is outside the convex hull of its columns, since a nonzero nonnegative null vector would give an unbounded ray. The hull point nearest zero has positive inner product with each column. Approximate it rationally and scale each slack by its corresponding positive inner product. This makes total mass constant and positive. Pull back the objective using the rational affine inverse of the slack map and replace constants by multiples of the fixed mass form to write it as uᵀQu. This Q is positive definite on ker C.

**Finding a suitable edge.** Take two distinct strict maxima. The edge graph is connected. For instance, towards the unique optimum of a generic linear objective every other vertex has an improving incident edge, since its feasible cone is generated by the incident edges. Among edge walks between the two maxima choose one maximizing the minimum of the quadratic over the whole walk, including edge interiors. Call this minimum h₀. It exists since there are finitely many edge minima. Break ties by minimizing the number of traversed edges with minimum h₀. The first and last edges imply h₀ is strictly below both endpoint values.

If h₀ occurred at an intermediate vertex, the derivatives along the two used outgoing directions there would be nonnegative. Immediate backtracking could be erased. Otherwise the two edges belong to a common polygonal two-face by simplicity, obtained by retaining all the other active facets at that vertex. Every direction from the vertex into this polygon is a nonnegative combination of the two edge directions. Strict convexity makes the value strictly greater than h₀ everywhere else in the polygon. Going around the rest of its boundary would improve the chosen walk, a contradiction.

Thus a minimizing point y occurs inside an edge, where the edge derivative vanishes. It is rational by minimization of a strictly convex rational quadratic on a rational segment. For any polygonal two-face containing this edge, the derivative into that face transverse to the edge is strictly negative. Otherwise the gradient would be nonnegative on the whole half-plane into the polygon and strict convexity would again allow bypassing the edge along the rest of the boundary. In dimension one the transverse condition is vacuous.

**One exceptional factor.** The support of y has size s+1. Choose a coordinate z varying along its edge. Appending its coordinate form to C gives an invertible matrix on that support. The vanishing edge derivative means that (Qy) on the support lies in the row span of the restricted C, so the extra multiplier can be taken to be zero. Every inactive gap is strictly positive. In fact allowing one more slack to become positive while fixing the other zeros gives a two-face containing the edge. In standard form this follows directly by solving on s independent occupied columns, so the new coordinate can increase from zero, and the resulting face has dimension two. The transverse derivative just proved is twice the negative gap. At each of the m chosen ordinary vertices all gaps are strictly positive by the outgoing derivatives.

Use k ordered copies with one y and k−1 chosen vertices. Impose one additional row fixing the sum of the k coordinates z. For any common right side, these tuples have invertible global support matrices by the same ordinary-then-exceptional solve used above. The shared multiplier is zero. Distinct tuples have distinct supports by their sizes and the uniqueness of each vertex on its support. For each k the family is finite, so take common bounds on the inverse norms and positive lower bounds on the masses and gaps. The uniform rational solution above supplies one integer penalty T giving at least this many ESSs of the same rational game.

Choose the right side by counting. For uniform independent ordinary choices, the sum of the k−1 charges lies within twice its standard deviation of the mean with probability at least 3/4, with the constant case immediate. These sums lie on a fixed rational lattice, hence this interval contains at most O(√k) possibilities. Some sum occurs at least a constant times m^(k−1)/√k times. Add the fixed charge of y and allow all k locations for it. This proves the claimed count.

**Passing to γ.** Any certified game A of size n with N listed ESSs gives U_(tn) ≥ N^t for every t. Take t diagonal copies of A with all cross-copy entries equal to a rational B larger than every entry of A. For chosen ESSs p_i of values v_i, use block masses proportional to 1/(B−v_i). The active payoffs then agree and inactive gaps scale by the positive masses. Write a supported tangent vector in block i as a_i p_i + z_i with 1ᵀz_i = 0 and Σ a_i = 0. Stationarity reduces the quadratic form to Σ z_iᵀ A z_i + Σ(v_i−B)a_i², strictly negative for any nonzero such vector. Thus γ ≥ N^(1/n). Applying this to any k with c₀√k > 1 gives the theorem's strict inequality.

For the concrete game the N reference points u are themselves strict maxima of the convex quadratic on the bounded slice Mx = b, x ≥ 0. Indeed any nonzero feasible direction there increases at least one empty coordinate by invertibility of M_S, and the positive gaps make its derivative strictly negative. The slice uses 1,764 nonnegativity inequalities in affine coordinates. The theorem therefore applies directly.

## Replay

Run `python3 -I run.py`. All arithmetic uses unbounded integers. The checker lists the nonzero contributions by μ, multiplies the counting polynomials with truncation above degree 377 and verifies the decimal enclosure by exact powering. It reports a 310-digit N satisfying

    1.64399 · 80640^63 < N < 1.64400 · 80640^63.

A separate local cross-check inverted the ordinary and augmented constraint matrices directly over the rationals. It obtained the same histograms and the same N by encoding polynomial coefficients as digits in base 2^1100.
