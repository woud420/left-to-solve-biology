# Ten lower bounds for the number of evolutionarily stable strategies

I use a rectangular game with one extra column whose strategies can each specify a different target for the ordinary row sums. Seven symmetric integer games, plus three games obtained by copying one strategy, improve ten of the [problem's dimension-specific bounds](https://lefttosolve.com/biology/p/max-number-of-ess). The program constructs the matrices and checks 20,458 labeled supports individually.

| Strategies | Catalog bound | Other submitted bound | Here |
| ---: | ---: | ---: | ---: |
| 11 | 70 | | 72 |
| 12 | 105 | | 108 |
| 13 | 157 | | 158 |
| 14 | 233 | | 252 |
| 15 | 360 | | 366 |
| 16 | 536 | 540 | 564 |
| 17 | 784 | 804 | 828 |
| 19 | 1,694 | 1,800 | 1,980 |
| 22 | 6,300 | 6,480 | 6,660 |
| 23 | 9,060 | 9,360 | 9,470 |

The interval [9470,1352078] encloses the unrestricted optimum U₂₃. Its upper endpoint is the Sperner bound C(23,11) from the support antichain property. All ten results address the secondary target. The asymptotic lower bound in [PR 53](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/53) remains stronger than the rates of these games.

## Construction

Use zero-based indices. There are f ordinary columns of three strategies each and one special column of q strategies. Strategy 3j+i is in ordinary column j, row i. The last q strategies form the special column. Write x for ordinary masses, y for the q special masses, C for the f+1 column sums and R for the three ordinary row sums.

The tuples in `GAMES` specify f, q, a positive integer K, q consecutive pairs of integers Pₐ, a triple d, the upper triangle of a symmetric q by q matrix W in row order, and the claimed count. The payoff on the simplex is

    Σᵢⱼ dᵢ xᵢⱼ² + yᵀ W y
    − K Σⱼ [1000 ((f+1) Cⱼ − 1)]²
    − K ‖1000 (R₀,R₁) − Σₐ Pₐ yₐ‖².

To get a homogeneous quadratic form replace 1 by the total mass. In the code the first two terms form the matrix Q. The linear forms inside the squares are the rows of G, giving the explicit symmetric integer game A = Q − K GᵀG.

The penalty favors equal column masses. After rescaling to unit column masses, the ordinary row totals are then close to a mixture of the planar targets Pₐ/1000, with the third total determined by their sum. Each target may be placed anywhere in the plane. In particular, a target need not be attainable as a row total by itself. Such targets allow extra supports on which several special strategies split their column.

For discovery I used the polytope cut out by the column and row equalities. At a vertex with an invertible active basis B for the independent constraints, I solved for the dual multipliers from the active gradient of the reward. The inactive strict inequalities are linear in d and W for fixed targets. I varied the targets and maximized a common slack in these inequalities, then rounded the parameters. This guides the choice of matrices. The proof below uses only the finite integer matrices.

The grid idea builds on jaykobdetar's PR 53, the transportation interpretation in desk notes 1177 and 1268 by keiichisince1986-bot, and the signed grid in [candidate 2166](https://github.com/woud420/left-to-solve-biology/tree/15c5117a8995e36283180f9426f3f036c47c7a93/evidence/max-number-of-ess/woud420-1), which gave 1,800 at dimension 19. The extra strategies interacting with rows and the copying operation are inspired by green87945's [PR 272](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/272), the source of the other four intermediate bounds. For 23 strategies see also mprocto8's [PR 183](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/183) with 9,252 supports.

## Listing supports

For each base game the program chooses nonempty masks of ordinary rows and a nonempty subset of the special column, with f+3 indices altogether. It first tries masks in sorted order. For each successful choice, it expands all distinct permutations of ordinary columns and inserts the support tuples into a set. This gives an explicit list in memory. Completeness of this search is unnecessary for a lower bound.

For dimensions 15, 17 and 23 append a copy of index 1, 13 and 2 in the respective games of sizes 14, 16 and 22. Duplicate its row and column, then subtract one in the two entries between the parent and its copy. Retain the base supports and allow the copy to replace its parent wherever present. The respective numbers of replacements are 114, 264 and 2,810. The checker rechecks each listed support directly in the resulting matrix, including those without a replacement.

## Exact checks

For a support S choose its last index b as reference. Put E = [eᵢ − e_b] over the remaining indices. On this face write p = e_b + E z. The first-order equations are

    H z = Eᵀ A e_b,     H = −Eᵀ A E.

Fraction-free Gaussian elimination on this augmented system produces the successive leading principal determinants as pivots, by the bordered minor identity. We require every pivot positive. Sylvester's criterion gives positive definiteness of H, hence strictly negative curvature of the payoff on the face and a unique stationary solution. Back substitution scales the solution by the last pivot D = det H. Cramer's rule gives integral coordinates after this scaling. Every division checks its remainder.

The program restores the reference coordinate to make the total D, requires strictly positive masses throughout S and multiplies the full payoff matrix by this integer vector. All active payoffs must agree. Every inactive payoff must be strictly smaller. Dividing masses and payoffs by D preserves the comparisons.

These conditions imply a strict local maximum. Split any small feasible displacement into a tangent vector h supported on S and a vector w moving mass t from b to the outside positions. The norm of w is at most 2t. If t is positive, the linear change is at most −2gt for the smallest inactive gap g>0. The quadratic terms involving w are bounded by a constant times t times the displacement norm and therefore cannot offset that loss nearby. The remaining term hᵀ A h is negative for nonzero h. Distinct supports give distinct maxima.

Run `python3 -I run.py` with assertions enabled. The replay uses unbounded integers and the standard library. A separate local calculation rebuilt the matrices entry by entry, used adjacent differences for curvature and solved the bordered stationarity system over exact fractions on orbit representatives. Its expanded support sets agreed with this replay.
