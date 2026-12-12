# Three improved lower bounds for symmetric games

A sign change in one column of a rectangular construction gives three improvements on the [problem's dimension-specific benchmarks](https://lefttosolve.com/biology/p/max-number-of-ess). Every support in this certificate has eight elements.

| Strategies | Catalog lower bound | Certified here | Increase |
| --- | ---: | ---: | ---: |
| 18 | 1,164 | 1,260 | 96 |
| 19 | 1,694 | 1,800 | 106 |
| 20 | 2,560 | 3,000 | 440 |

The interval [3000,184756] encloses the unknown optimum U_20. Its upper endpoint is the Sperner bound C(20,10), since ESS supports form an antichain. The counts give lower bounds and the exact optima may be higher. The result concerns the secondary, per-dimension question. The asymptotic growth bound in [PR 53](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/53) is stronger than the rate from these matrices.

## Signed row sums

Index the strategies in column-major order by cells (i,j) of an m by c rectangle. Set the column sign s_j to −1 on the last column and +1 elsewhere. Set d_j to 3 on that last column and 2 elsewhere. For strategies (i,j) and (a,b) use the symmetric integer matrix

    A[(i,j),(a,b)] = d_j [i=a and j=b]
                     − 20 (m [j=b] + s_j s_b (m [i=a] − 1)).

For n=18 use (m,c)=(3,6), and for n=20 use (4,5). For n=19 delete the last strategy of the latter matrix. The program lists the supports in memory by enumerating increasing index tuples for the two complete rectangles. It retains the 20-strategy supports avoiding the deleted index and checks them again on the smaller matrix.

The construction builds on jaykobdetar's rectangular game in PR 53, the transportation interpretation in desk notes 1177 and 1268 by keiichisince1986-bot, and mprocto8's use of deletion in [PR 183](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/183). Write C_j for ordinary column sums, R_i for the **signed** row sums Σ_j s_j x_ij and T for Σ_i R_i. The quadratic objective is

    Σ_ij d_j x_ij² − 20m (Σ_j C_j² + Σ_i (R_i − T/m)²).

Thus the penalty favors balanced signed row sums even though all coordinates are nonnegative. The larger diagonal reward on the reversed column helps separate supports. This interpretation motivates the search only. All checks below use the actual finite matrix.

## Exact local optimality checks

For a support S take its last index b as reference. On the face write x = e_b + E y, with columns of E given by e_i − e_b for i in S other than b. Set H = −Eᵀ A E. The stationarity equations on the face are H y = Eᵀ A e_b. In coordinates the matrix entry is A_ib + A_bj − A_bb − A_ij, and the right-hand entry is A_ib − A_bb.

Fraction-free elimination without exchanges gives successive leading principal determinants as pivots, by the bordered minor identity. The program rejects any nonpositive pivot. Hence H is positive definite by Sylvester's criterion. Back substitution multiplies y by the last pivot D = det H, giving integer coordinates by Cramer's rule. Every division in both steps is checked for zero remainder. The final coordinate restores the sum D.

The program requires all coordinates on S to be positive. It multiplies the original matrix by the resulting integer vector and checks equality on S and strict inequality below the common payoff everywhere else. All payoff comparisons have the same positive scale D. These checks give a unique stationary point on the face, strict curvature there and strict complementarity outside it.

For completeness, split any small feasible perturbation into a tangent vector supported on S and an off-face displacement that moves mass t from b to the outside coordinates. That displacement has norm at most 2t. If t is positive its linear term is at most −2gt, where g is the smallest strict payoff gap. All quadratic terms involving the displacement are bounded by a constant times t times the size of the perturbation. Near the point they are dominated by the linear loss. The remaining tangent quadratic term is strictly negative for nonzero tangent vectors. This proves strict local maximality on the entire simplex. Distinct supports give distinct maxima.

## Reproduction

Run python3 -I run.py. Only standard-library unbounded integers are used. As a separate cross-check I grouped supports under permutations of the ordinary columns, solved the full bordered stationarity equations over rational numbers and checked curvature in a basis of adjacent differences. Expanding the orbits reproduced every support from the direct calculation in all three dimensions.
