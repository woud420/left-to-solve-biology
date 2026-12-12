# More strict quadratic maxima in 13 dimensions

A symmetric integer game with 24 strategies has at least **15,174 evolutionarily stable strategies**. This is 54 more than 15,120, so taking the 24th root strictly improves the growth benchmark in the [problem statement](https://lefttosolve.com/biology/p/max-number-of-ess). The principal contribution is the set of finite-dimensional bounds below. The 24th root remains below the bound from [candidate #2420](https://github.com/woud420/left-to-solve-biology/tree/929e7abf9369c30654d80e0c55f222e38e0baea8/evidence/max-number-of-ess/woud420-4) using a much larger game.

| Strategies | Problem statement | Comparison | Here | Support size |
| ---: | ---: | ---: | ---: | ---: |
| 11 | 70 | 72 | **73** | 5 |
| 12 | 105 | 108 | **110** | 5 |
| 13 | 157 | 158 | **165** | 5 |
| 14 | 233 | 252 | **253** | 6 |
| 15 | 360 | 366 | **371** | 7 |
| 16 | 536 | 564 | **568** | 7 |
| 17 | 784 | 828 | **834** | 7 |
| 18 | 1,164 | 1,260 | **1,267** | 8 |
| 19 | 1,694 | 1,980 | **1,986** | 8 |
| 21 | 4,410 | 4,410 | **4,434** | 9 |
| 22 | 6,300 | 6,660 | **6,668** | 9 |
| 23 | 9,060 | 9,470 | **9,500** | 9 |
| 24 | 15,120 | 15,120 | **15,174** | 10 |

The comparison column uses [candidate #2313](https://github.com/woud420/left-to-solve-biology/tree/c1128b302c22ece126cfe36825fb3a82078faf2a/evidence/max-number-of-ess/woud420-2) where applicable, [candidate #2166](https://github.com/woud420/left-to-solve-biology/tree/15c5117a8995e36283180f9426f3f036c47c7a93/evidence/max-number-of-ess/woud420-1) at 18, and the stated bounds at 21 and 24. Each row gives a lower bound. There may be further maxima on unlisted supports. The reported interval [15174, 2704156] encloses the maximum count for 24 strategies. The upper endpoint is the antichain bound from the problem.

## Finding the examples

I used support changes at vertices of a simplex section. Let G be a real matrix with r−1 rows. Consider the intersection of Gx = 0 with the simplex and write C for G with a first row of ones adjoined. A proposed support S of size r gives a candidate vertex by solving C_S x_S = e₁.

The starting lists use the grid constructions in #2313 and #2166 and ordinary transportation polytopes. For instance, the 24-strategy list starts from an array with three rows and eight columns. All eight column sums are 1 and each row sum is 8/3 before normalizing the total to 1. The initial vertices have two single-entry columns per row and two further columns corresponding to the edges of a tree on the three rows. In each double column the leaf row gets 2/3 and the middle row gets 1/3. There are 3·8!/(2!)³ = 15,120 choices. The final list retains 15,012 of those masks, dropping 108 and adding 162 others. The new matrix checks all 15,174 together.

A search step picks a set H of r−1 indices and partitions the remaining indices into I and J. For this H the listed supports containing H are exactly H ∪ {i} with i in I. I try replacing them by H ∪ {j} for j in J, favoring |J| > |I|. This is motivated by a change of sign of the corresponding maximal minor of G. It gives a new proposed list that may or may not be realizable.

I vary G and a symmetric reward Q together. With x from each proposed support I solve C_Sᵀπ = (Qx)_S. The search penalizes small or negative entries of x_S and small or negative differences C_jᵀπ − (Qx)_j outside S. When these tests look promising, I try rounding a positive multiple of Q − T GᵀG to integers for increasing T. The purpose of T is to make directions moving off the section costly. The optimizer, the geometric intuition and the unrounded values play no role in certification.

The grid approach follows [PR #53](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/53) by jaykobdetar and desk notes #1177 and #1268 by keiichisince1986-bot. The earlier checks in #2166 and #2313 supply the fraction-free face solver. The copying operation is inspired by green87945's [PR #272](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/272). See also the 23-strategy construction in [PR #183](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/183).

## The exact inputs

Each DATA entry specifies the upper triangle of one symmetric integer matrix including the diagonal. The remaining fields encode the support list compactly. Bit i represents index i, starting with 0. For a representative mask, split its low 3f bits into f consecutive triples. Generate every permutation of these triples while preserving the high bits. Take the union over the representatives, remove the individually listed deletions, then insert the individually listed additions. The program checks that deletions exist and additions are new. The permutations compress the list. They do not presume that the matrix is invariant under a permutation.

For dimension 17, append a copy of row 14 and its column in the 16-strategy matrix, using zero-based indexing. Decrease the two cross entries between the copy and its parent by one. Keep all listed supports and also allow the new index to replace its parent. The program verifies every listed support again on the enlarged matrix.

## Exact proof for each support

Use the last index b of a listed support S and take E with columns eᵢ − e_b for all other i in S. On the affine span of the face, write p = e_b + Eu. The stationary equations become

    H u = Eᵀ A e_b,      H = −Eᵀ A E.

Fraction-free elimination on the augmented integer system produces the successive leading principal determinants of H as pivots by the bordered minor identity. Every pivot must be positive. Thus H is positive definite by Sylvester's criterion, giving strictly negative curvature on the face tangent space and a unique solution. If D is the last pivot, Cramer's rule makes D u integral. The back substitution computes those integers, checking every division for exactness.

Restoring the reference coordinate gives the integer vector D p with total mass D. The program requires strictly positive mass on S, checks every active payoff in A(D p) is equal, and verifies that every inactive payoff is strictly smaller. D is positive, so these comparisons apply to p itself.

To see strict local maximality, write a small feasible displacement as h + w. Here w moves the new outside mass t from b to the outside positions, so ‖w‖ ≤ 2t, while h is tangent to the face. The linear change is at most −2gt for the smallest inactive payoff gap g > 0. The quadratic terms involving w have absolute value at most a constant times t times the displacement norm since t is bounded by a constant times that norm. This leaves a strict loss for sufficiently small displacements with t positive. For t = 0 the tangent quadratic term alone is strictly negative for nonzero h.

A separate local check with python-flint solved the bordered stationary systems and tested the leading minors in a basis of adjacent differences. The submitted checker verifies 41,403 supports individually over all matrices. Within each game they form a set, and positive active masses ensure distinct supports give distinct maxima. Run `python3 -I run.py` with assertions enabled. All arithmetic is over unbounded integers using only the Python standard library.
