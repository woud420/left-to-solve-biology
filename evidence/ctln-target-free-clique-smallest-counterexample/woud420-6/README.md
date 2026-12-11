# Three minimal nonclique CTLN topologies

Across the entire legal parameter region, exactly three nonisomorphic six-vertex digraphs admit a linearly stable positive full-support equilibrium and are noncliques. No smaller nonclique does. This is an exact integer and rational computation. The claim interval refers to the global minimum order. The standard parameter pair has a separate minimum.

Encode missing arcs into vertex \(i\) by the bits of row \(i\), with bit \(j\) representing the absent arc \(j\mathbin{\to}i\), and all diagonal bits zero.

| Missing-arc rows | Legal \(\varepsilon\) | Legal \(\delta\) |
|---|---:|---:|
| (8, 8, 24, 48, 33, 22), Geneson | 1/41 | 16/615 |
| (8, 8, 24, 48, 34, 22) | 1/41 | 16/615 |
| (8, 12, 24, 48, 33, 21) | 15/511 | 480/15841 |

The checker verifies stability, positivity and nonzero principal determinants and Cramer numerators at all three rational witnesses. It checks every nonempty induced subset for the latter two properties. [Geneson's example](https://arxiv.org/abs/2607.21396) · [Earlier exact five-vertex exclusion, PR #63](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/63)

The first two digraphs have identical characteristic and permission polynomials, so they have the same full-support stability region. For the third, put \(w=\delta/\varepsilon-1\). It has a positive stable full-support equilibrium at every legal pair with \(0<w<w_*\), where \(w_*\) is the unique positive root of
\[
1-10w-23w^2-19w^3-7w^4-w^5=0.
\]
The checker brackets \(w_*\) between 0.08302480385504 and 0.08302480385505. The polynomial is strictly decreasing on the positive axis and is one of the equilibrium numerators. On \(0\le w\le0.084\) all other permission conditions and all stability conditions are strictly positive for every legal value of the second parameter. The checker proves this by viewing them as polynomials in the nonnegative second parameter, with every coefficient strictly positive in the Bernstein basis over that finite \(w\) interval. Thus the third digraph's phase boundary in the legal region is a loss of strict positivity.

## Completeness

Every stable nonclique support restricts to a positive stable full-support equilibrium on its induced graph. A clique with an outside target cannot support a fixed point, because the target receives strictly positive net drive. A minimal counterexample can therefore be sought among nonclique full-support graphs.

At each order, the checker covers every labelled graph of order one smaller by explicitly marking all relabelings of each representative in a binary array indexed by the off-diagonal adjacency word. It then tries both independent sets of incident arcs of a new vertex. Deleting a vertex from any target graph yields one of the marked smaller orbits, so at least one extension represents each isomorphism class. The surviving rows are canonically relabeled using the pair of in-degree and out-degree as the primary vertex order and exhausting permutations within each tied class. The three positive results remain distinct after canonicalization.

## Exact tests

For the nonedge matrix \(N\) and all-ones matrix \({\bf J}\), set
\[
K=I+\beta N+\tau{\bf J},\qquad
\beta=1+\delta/\varepsilon=2+w,\quad
\tau=(1-\varepsilon)/\varepsilon=(1+r)/w.
\]
The legal domain is exactly \(w>0,\ r>0\). The active Jacobian is \(-\varepsilon K\). If \(Kx=\mathbf1/\varepsilon\) with \(x>0\), then \((I+\beta N)x=(1/\varepsilon-\tau\sum_i x_i)\mathbf1\). The scalar on the right is positive because \(I+\beta N\) is nonnegative with positive diagonal. A vertex with zero missing in-degree and positive missing out-degree is impossible. Its own coordinate equals that scalar, so it sends more than the scalar into a receiving row.

Write \(s,b\) for the counts of unordered pairs with one and two missing arcs, respectively. The second coefficient of \(\det(zI+K)\) is
\[
\binom n2(1+2\tau)-\beta\tau(s+2b)-\beta^2 b.
\]
Hurwitz stability requires this to be positive. Since \(1/\tau < \beta-2\), it follows that \(s+2b<\binom n2\).

Cramer's rule makes each equilibrium numerator a coordinate of \(\operatorname{adj}(I+\beta N)\mathbf1\). The \(\tau\) contribution to a Cramer determinant vanishes because it can be subtracted using the replaced column. Stability gives a positive denominator, so every numerator must be positive. The Faddeev–LeVerrier matrices of \(N\) give these polynomials and the characteristic coefficients of \(N\). The determinant identity for a rank-one update then gives the coefficients \(P_k\) of \(w\det(zI+K)\) as polynomials in \(w,r\), with \(P_0=w>0\).

The first screen uses fixed-width NumPy integers for matrices of order at most six. The entries of the \(k\)th Faddeev–LeVerrier coefficient matrix are sums of \(k\)-minors of a zero-one matrix. A determinant of a \(k\)-minor has magnitude at most \(k!\), with at most \(\binom{6}{k}\) summands in an entry. This keeps all matrix products and the shifted Bernstein basis calculation within their integer types. The subdivisions and the subsequent arithmetic use Python integers.

The remaining necessary conditions are positivity of the characteristic coefficients and leading Hurwitz determinants. For orders five and six an additional condition comes from the Hermite–Biehler theorem. The even and odd parts have distinct negative roots as polynomials in \(z^2\). Their quadratic and cubic discriminants are positive. A cubic with three distinct negative roots also satisfies the two strict Newton inequalities used by the checker.

Use \(x=w/(1+w)\), \(y=r/(1+r)\) to cover the positive quadrant by the interior of a unit square. Multiplying by the appropriate powers of \(1-x,1-y\) leaves the signs unchanged and gives a polynomial on that square. Integer Bernstein coefficients are obtained by dividing each original monomial coefficient by the relevant binomial coefficients and clearing positive denominators. Powers of \(w\) and \(r\) common to a polynomial can be discarded first. If every coefficient of one necessary polynomial is nonpositive, the entire box is excluded. Integer de Casteljau subdivision covers the remaining boxes. A graph that reaches the bound on subdivision without exclusion causes the program to fail. The three witnesses are checked separately by the sufficient Hurwitz conditions and exact principal determinant and Cramer signs.

Run `python3 -I run.py` with NumPy. The output lists the surviving and excluded counts by order, the three witnesses and the rational isolation of the third phase boundary, then prints `{"interval":["6","6"]}`.
