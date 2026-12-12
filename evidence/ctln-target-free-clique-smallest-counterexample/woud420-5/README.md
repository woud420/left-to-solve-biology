# Nine is the minimum at the standard CTLN parameters

At epsilon = 1/4 and delta = 1/2, the smallest CTLN counterexample has nine neurons. The program checks the nine-neuron witness from [PR #54](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/54) and excludes every smaller order. Its interval refers to the minimum at these fixed parameters. [PR #121](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/121) supplies the separate existence result at every order from nine upward.

## Reduction to finite graphs

For a proposed support, let N[i,j] equal one when arc j to i is missing. The scaled active matrix is A = I + 3(J + N), where J has every entry one. Stability requires positive real parts for the eigenvalues of A, and permission requires A x = 4·1 with x positive for unit input. A clique with an outside target cannot be a support because the input at the target is strictly positive. Any smaller counterexample must therefore give a stable permitted nonclique on its induced support. The nine-neuron positive control has full support.

The search covers orders two through eight. It chooses the lexicographically largest row-mask list among the relabelings with decreasing row degrees. In a block of equally graded future vertices that have identical bits in earlier rows, the current row has zeroes followed by ones in increasing column order. Otherwise a swap within that block increases the current row without changing any earlier row. For pairs of assigned equal-degree vertices, the checker compares against the transposition through the first swapped row and all assigned rows before the next swapped row. No later row can reverse an earlier lexicographic decision. It also discards a root row if an equally graded candidate has a larger profile of missing sources. The profile compares the counts in degree blocks from the most significant columns to the least significant. The root's bits are maximal within each block for its count, subject to the root diagonal being zero. Swapping the root with a row whose profile is larger, then maximizing the new root's bits within each block, would yield a larger first row. These restrictions all retain the lexicographically largest representative.

If a missing row is zero, its column is also zero in a permitted graph. To see this, divide the positive equilibrium by the positive common right-hand side to obtain (I+3N)y=1. The zero row forces y[i]=1, while a used column forces y[i]<1/3. The same equations rule out a pair of rows of A with strict coordinatewise domination. At this stage the program also keeps only diagrams whose missing arcs and reciprocal missing pairs fit the positive second characteristic coefficient. A used degree-one row forces its source above 2/9. Two such sources cannot appear in any row, and every other source in a row with one of them must be below 1/9. Finally a used row of degree one or two must have at least one source above 1/9.

For each prefix, packed option masks apply the same compatibility and symmetry tests to every admissible next row. A packed column records which earlier rows point back to the new row. Its intersection with the chosen row gives the exact number of added reciprocal pairs. Directed triangles are accumulated when their largest-index row is assigned, so each triangle is counted once.

## Algebraic tests

Write det(sI+A) = s^n + c1 s^(n−1) + … . Newton identities compute its coefficients from the traces of powers of A. Up through fourth degree, the terms are expressed as counts of paths and closed walks in N, with the contributions of J collected separately. For orders at most eight, the row sums of A are at most 46. The floating-point matrix products and trace sums use nonnegative integers and stay within the exact binary64 integer range. The binary32 square, cube and fourth-power entries stay below 46^4 < 2^24. The later, signed Newton sums fit in int64, which has substantially more room than the trace and coefficient bounds.

The program also checks necessary Perron inequalities. Repeated missing rows and repeated zero columns each give a lower bound on the multiplicity of the unit eigenvalue. Deflate this many unit factors. If the residual trace is t, its second coefficient is c2 − r·c1 + r(r+1)/2 for r removed factors. It must be positive. For the Perron root R of A, stability gives R < t. Removing R leaves a nonnegative second coefficient, with zero allowed for a single remaining eigenvalue. Thus c2(residual) ≥ R(t − R). Since R ≥ 1+3n > t/2, this is a lower bound on R. The code rounds the implied bound on (R−1)/3 downward with an integer square root.

For λ greater than the maximum missing degree, let Wk count all length-k directed walks in N, including W0=n. Then f(λ) = Σ Wk/λ^(k+1) is strictly decreasing, and f((R−1)/3)=1 by the rank-one resolvent identity for J+N. A few terms bound f below. Above, the remaining walks grow by at most the maximum missing degree per step. These exact integer comparisons allow rejection from a short row prefix or after computing path counts. The program uses the upper bound on R from the residual trace and the lower bound from its residual second coefficient.

Necessary characteristic coefficient and small Hurwitz-minor tests reject additional matrices. The remaining Routh table is propagated with outward binary64 intervals and scaled only by positive leading entries. An ambiguous pivot falls back to exact integer Hurwitz determinants. The surviving stable matrices are tested for positive equilibrium by exact Bareiss/Cramer determinants. The known nine-neuron control is also checked entirely with Python integers. Its full support leaves no outside inequalities.

## An exact cutoff at order eight

This shortcut uses CleitinBala’s [candidate #719](https://github.com/CleitinBala/left-to-solve-biology/tree/32a94a6dfe46a1578c39f9b828da60ebe82c8062/evidence/ctln-target-free-clique-smallest-counterexample/CleitinBala-3). The recurrence below uses consecutive Newton inequalities for the even and odd coefficients. The graph search and the witness are unchanged.

Write h for the number of missing arcs plus the number of reciprocal missing pairs. For M = J+N, tr(M) = 8 and tr(M²) = 64+2h. Write bⱼ for the coefficients of det(zI+M), in descending order. Then b₀=1, b₁=8 and b₂=−h. Since A = I+3M,

    det(zI+A) = Σⱼ 3ʲ bⱼ (z+1)^(8−j).

In particular c₁=32 and c₂=196−9h. All coefficients must be positive for strict stability, so h≤21. Given b₀ through bₖ₋₁ the displayed identity fixes cₖ modulo 3ᵏ. The second Hurwitz determinant gives c₃<32c₂.

For k≥4, let r be the parity of k, d=4−r and j=⌊k/2⌋. By Hermite–Biehler, strict stability makes each parity part a polynomial in z² with negative real roots after removing the factor z from the odd part. Newton’s inequalities give log concavity of c₂ⱼ₊ᵣ / binom(d,j), so

    cₖ ≤ (d−j+1)(j−1)cₖ₋₂² / ((d−j+2)j cₖ₋₄).

For each h from 19 through 21, check_budget enumerates the positive integers satisfying these bounds and congruences, recovering each bₖ by exact division. It tests every completed polynomial with integer Hurwitz determinants. The respective numbers of completions are 11, 0 and 0. None is strictly stable. The graph search can therefore stop at h=18. As an extra check, extending this calculation down to h=18 gives 14 stable polynomials among 1,959 completions, so the same argument cannot exclude that level.

## Replay

Run the project checker with Python 3.12 and NumPy. The final line is {"interval":["9","9"]}. The project’s offline Docker runner reproduced the same interval in 96 seconds with the order-eight cutoff.
