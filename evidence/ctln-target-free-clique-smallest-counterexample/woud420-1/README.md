# Standard-parameter CTLN counterexamples for every order from 53 upward

At the fixed parameters of question (b), `(epsilon, delta) = (1/4, 1/2)`,
there is a globally nondegenerate CTLN with a linearly stable,
full-support nonclique fixed point for every integer `n >= 53`.
The interval `["1", "1"]` encodes the answer yes to the separate existence
question in (b). The family proves existence at every stated order. The
least order at these parameters is a separate quantity. The existing
[PR #54](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/54)
gives a nine-vertex witness and excludes orders through seven.

## Graph and equilibrium

Take seven vertex classes of sizes `(1, 1, 1, 3, 4, 1, k)`,
where `k >= 42`. Each class is a directed clique. Between distinct
classes include every arc except those specified in `MISSING` in
`run.py`. The ordered pair `(i, j)` in that set means that all arcs
from class `j` to class `i` are absent. The support uses every
vertex, so the omitted arcs make it a nonclique and there are no
off-support inequalities.

Write `N` for the missing-arc matrix on the expanded graph and `N0`
for its seven-class matrix. At the standard parameters, the full
active matrix scaled by four is `A = 4(I - W) = I + 3J + 3N`,
where `J` is the all-ones matrix. On class-constant vectors its
quotient is `Q = I + 3(1 + N0)diag(w)`, where `1` in the parentheses
is the all-ones matrix and `w` lists the class sizes. On the complementary
subspace of vectors summing to zero within every class, both `J` and
`N` vanish, so `A` acts as the identity.

The checker solves `Bv = 1` by exact Cramer's rule, with
`B = I + 3N0 diag(w)`, and checks the residual and every sign of `v`.
The last column of `N0` vanishes, so the same vector works for every
`k`. Since `Q = B + 3·1·w^T`, the quotient equilibrium at unit drive
is `4v/(1 + 3 w^T v)`. It lifts to a strictly positive solution of
`Ax = 4·1`.

## Stability and nondegeneracy

The coefficients of `det(sI + Q)` are sums of principal minors. They
are affine in `k` because only one column of `Q` changes. The leading
Hurwitz determinant of order `j` is consequently a polynomial in
`h = k - 42` of degree at most `j`. The program uses exact integer
determinants at `h = 0, ..., j` and forms the forward differences
at zero. These are the coefficients of the polynomial in the basis
`binom(h, r)`. Its constant coefficient is positive and all the
others are nonnegative. Since each binomial term is nonnegative at
every nonnegative integer `h`, all seven leading Hurwitz determinants
are positive throughout the family. Routh–Hurwitz and the
class-zero-sum subspace calculation then show that every eigenvalue
of `-A/4` has strictly negative real part.

Every nonempty principal submatrix of `A` is congruent to the identity
modulo three. Replacing one of its columns with the all-ones vector
still gives determinant one modulo three, since only the replaced
column's original diagonal entry contributes. This proves global
nondegeneracy at every order. The proof uses integers and rational
numbers throughout, with no rounding or numerical error budget.

## Sources

The clique blow-up and zero-column clone construction are adapted from
Lemmas 2.2–2.3 and the `k = 2` construction of
[Unbounded Parameter Thresholds for Non-Clique Stable Fixed Points in CTLNs](https://arxiv.org/abs/2612.00072v2).
That paper varies the parameters with order at a fixed ratio. Here the
two parameters are fixed directly and the forward-difference test
certifies every integer clone size from 42 upward. The paper’s graph
construction is credited here. The chosen class sizes and the
fixed-parameter certificate are the contributions of this computation.
