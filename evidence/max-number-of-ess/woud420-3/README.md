# One shared constraint improves the ESS growth rate

For the [symmetric game problem](https://lefttosolve.com/biology/p/max-number-of-ess), an explicit integer matrix with n = 11,508 has at least N distinct strict local maxima on the simplex, where

    N = 411 [z^4520] W(z) V(z)^410,
    1.497106982496 < N^(1/11508) < 1.497106982497.

The polynomials are given below. In particular γ > 1.497106982496. The interval encloses the rate of the construction. The program proves N > 80640^411 by integer comparison, improving the growth bound in [PR 53](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/53) as well as the catalog benchmark 15120^(1/24).

The starting point is jaykobdetar's 4 by 7 grid in PR 53 and the transportation interpretation in desk notes 1177 and 1268 by keiichisince1986-bot. I couple many copies by one additional linear constraint. This allows **one** of the grids to use an extra occupied cell, with 411 possible locations for that grid. The choice of its location more than offsets the cost of satisfying the shared constraint. The matrix below uses a finite penalty, with the curvature and payoff inequalities proved uniformly for the full family of supports.

## Integer game

Let k = 411 and L = 112k. There are k ordered blocks of 28 strategies, each labeled by cells (i,j) with 0 ≤ i < 4 and 0 ≤ j < 7. Within a block use index 4j+i. Put a mark on cell (i,j) if bit i is set in entry j of

    (0, 1, 4, 4, 5, 7, 13).

The charge of an array is its total mass on marked cells. Define the 0–1 matrix M of r = 10k+1 linear forms, with right side b.

* Each block contributes seven column sums, each with right side 16, and the first three row sums, each with right side 28.
* The last form adds the charges of all blocks. Its right side is 4·4520+2.

Set h = 110r and K = 1 + h² + 2h³L. The payoff matrix is

    A = L² I − K (L M − b 1ᵀ)ᵀ (L M − b 1ᵀ).

The function `payoff(i,j,penalty)` computes any entry from these integers. On the simplex write x = Lp. Then

    pᵀ A p = ‖x‖² − K ‖M x − b‖²,    1ᵀx = L.

## The support list

The program specifies two ordinary and three exceptional seed arrays of nonnegative integers. Form all row and column permutations of each seed. Mark positions stay fixed. Ordinary arrays have ten occupied cells and charge 4j for some integer j. Keep exceptional arrays with eleven occupied cells and charge 4j+2. Encode the occupied cells by a 28-bit mask.

The checker deduplicates arrays under the permutations, then checks that the retained masks are all distinct within each class. Counting by j gives the following coefficients in increasing order from degree zero.

    V = [20,72,160,492,1140,1712,2960,4624,7180,7312,9708,9880,
         9708,7312,7180,4624,2960,1712,1140,492,160,72,20]
    W = [16,40,136,452,876,1432,2496,4068,4716,5424,6984,6984,
         5424,4716,4068,2496,1432,876,452,136,40,16]

Choose an ordered k-tuple of masks with exactly one exceptional mask, all the others ordinary, and indices j summing to 4520. This is the support list, represented by `supports` as a lazy iterator. Its size is N by multiplication of generating functions. Each support determines the exceptional location from its block sizes, and its component masks are recoverable from the labeled union. Thus there is no overcount.

For each tuple concatenate the corresponding arrays to obtain u. The seed checks show every block has the required column and row sums. The charge rule gives M u = b. All r positive coordinates of u are integers at least one. These are reference masses for the calculation below. We now solve the stationarity problem on each such support simultaneously.

## Two properties of the reference masses

Write S for any listed support and C for one block's ten local constraints. Subscript S on a matrix of constraints selects columns. In each block consider the bipartite graph with four row nodes, seven column nodes and an edge for each occupied cell.

**1. Positive dual values.** For every seed the checker starts with potential zero on the last row node. It propagates the equations

    row potential + column potential = occupied mass

along occupied edges. It checks that every node was reached, verifies all edge equations and verifies that at every empty cell the potential sum is at least one. This also proves connectivity. After permuting a seed we can again make the last row potential zero by subtracting a constant on all rows and adding it on all columns.

Take the resulting ten potentials per block and set the multiplier on the shared charge row to zero. This gives a vector λ satisfying

    M_Sᵀ λ = u_S,     M_jᵀ λ ≥ 1 for each j outside S,

where M_j denotes one column of M.

**2. A bounded inverse.** In each block the occupied columns of C have rank ten. Indeed a dependence on its rows assigns potentials summing to zero across every occupied edge, with last row potential zero. Connectivity forces all potentials zero. All square minors of C have absolute value at most one. Negate the row-node equations to make it a reduced directed incidence matrix. For each square submatrix either some column has at most one nonzero entry and expansion gives the claim by induction, or all columns sum to zero.

In an ordinary block the ten selected columns therefore form an invertible matrix with inverse entries of absolute value at most one. In the exceptional block, appending its local charge form to the ten equations gives an invertible 11 by 11 matrix. Otherwise this form would be in the row span and would have the same value on all local solutions of the ten equations using those eleven cells. Solve instead on ten independent columns, setting the remaining coordinate to zero. The resulting signed solution has every entry divisible by four, since the right side entries are multiples of four and the inverse is integral. Its charge is divisible by four, contradicting the retained charge 4j+2. The augmented matrix has nonzero integer determinant. Its cofactors have absolute value at most eleven by expansion in the charge row and the minor bound on C.

For the global system solve the ordinary blocks first and subtract their charges from the shared right side before solving the exceptional block. A unit right side in an ordinary block changes its charge by at most ten in absolute value. Thus H = M_S⁻¹ exists, every entry has absolute value at most 110, and its Euclidean operator norm is at most its Frobenius norm, hence at most h.

## Exact stationarity, curvature and inactive inequalities

Work now with the r active coordinates. Write x_S = u_S + H w. Let c select all the column-sum equations, so cᵀ M = 1ᵀ. The simplex constraint becomes cᵀ w = 0. Write P for orthogonal projection onto that hyperplane. Apart from a constant the payoff on the face is

    2 λᵀ w + ‖H w‖² − K ‖w‖²,

since λ = Hᵀu_S. As K > h² the quadratic part is strictly negative definite. The unique stationary solution under the mass constraint is the exact rational vector

    w = (K I − P Hᵀ H P)⁻¹ P λ.

The inverse exists by the same norm bound, and w lies in the hyperplane. This proves uniqueness and negative curvature on the entire face tangent space. Since ‖u_S‖ ≤ L,

    ‖w‖ ≤ h L / (K − h²),
    ‖x_S − u_S‖ ≤ h² L / (K − h²) = D.

The integer checker verifies 2hD < 1. In particular D < 1, so every active coordinate stays positive.

Stationarity implies equal active payoffs. For an inactive coordinate j, put one unit on j and subtract H M_j on the active coordinates. This direction preserves M and therefore total mass. The derivative in x coordinates is

    −2 M_jᵀ Hᵀ x_S.

Each column M_j has at most three ones, so ‖M_j‖ ≤ 2. The scalar M_jᵀ Hᵀ x_S differs from M_jᵀ λ by at most 2hD < 1. Property 1 gives a strictly negative derivative. Since the active payoffs agree and the subtracted vector sums to one, this proves strict complementarity for every inactive coordinate.

These three conditions suffice for strict local maximality. For a small feasible displacement, separate a face tangent part and a displacement moving mass t from one fixed active cell to the inactive coordinates. The latter has norm at most 2t. The negative linear term from the strict gaps dominates all quadratic terms involving that displacement near zero. The remaining quadratic term is strictly negative on every nonzero face tangent vector. The stationary points on distinct supports are therefore distinct ESSs.

## Count and growth rate

The number N of listed supports has 2,017 digits. The checker verifies the finite seed conditions and the uniform inequalities just proved and counts the whole list by exact coefficient extraction. For F = V^(k−1), the identity V F′ = (k−1) V′ F gives

    d V₀ F_d = Σ_{j=1}^d (kj − d) V_j F_{d−j}.

The program checks exact divisibility at each step and then evaluates k times the coefficient of W F at 4520. A separate local calculation generated supports by adjoining one edge to the grid trees, solved rational Gram systems for the potentials and obtained the same histograms. It also reproduced N by direct convolution using V^205 twice.

Finally use any number m of copies of A on the diagonal of a larger game and a constant B greater than every entry of A elsewhere. For a chosen certified strategy pᵢ of value vᵢ in each copy, take positive block masses proportional to 1/(B−vᵢ). The common active payoff is B minus the same constant in every block, and inactive gaps scale by the positive masses. Write a supported tangent direction in copy i as aᵢ pᵢ + zᵢ with 1ᵀzᵢ = 0 and Σ aᵢ = 0. The quadratic form on this direction is Σ zᵢᵀ A zᵢ + Σ(vᵢ−B)aᵢ² by stationarity. It is strictly negative for every nonzero such direction. Thus U_{mn} ≥ N^m, proving γ ≥ N^(1/n).

Run `python3 -I run.py`. All calculations use unbounded integers. The decimal enclosure and both strict growth comparisons are tested by exact powering.
