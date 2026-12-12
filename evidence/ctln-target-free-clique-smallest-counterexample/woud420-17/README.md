# How many vertices are necessary at large CTLN weight ratios?

Set $t=1+\delta/\varepsilon$, $s=1/\varepsilon-1$ and $b=t/s$. Legal weights correspond to $t>2$ and $0<b<t(t-2)$. Let $n$ be the number of vertices of any nonclique supporting a strictly stable full-support equilibrium.

* At **every** legal pair, $n>t$.
* If $t>3$ and $b$ is any integer with $t(t-3)\le b<t(t-2)$, then
  $$n>t^2-16t.$$
  Thus the worst-case order at each large real $t$ grows at least quadratically, with leading lower constant 1. For example take $b=\lceil t(t-3)\rceil$. No restriction on graph architecture is needed.
* More generally if $b=P/Q$ in lowest terms and $\log P=o(t)$ along a sequence of legal weights with $t\to\infty$, then $n\ge (1-o(1))\min\{b,t^2\}$. In particular this allows nonintegral $b\sim t^2$ of polynomial height.

All three bounds apply to the size of the active support of any counterexample. Restrict to that support. It must be a nonclique because on a clique the active fixed point is uniform and any outside target receiving all its arcs has strictly positive input. In detail, for common activity x on a clique of size k the drive equals [1+(k−1)(1−ε)]x. Subtracting k(1−ε)x leaves εx. The active stability test therefore reduces to the full-support problem below.

I also give explicit upper witnesses on the legal sequence $t=m$, $s=1/(m-3)$ at each integer from 4 through 40, and at 48, 56 and 64. In this range their orders are at most $2000m^4+96m^3$. For $4≤m≤32$ the upper bound improves to $1000m^4+64m^3$. These are finite checks. The universal quadratic lower bound and the two other lower bounds above follow from the proofs here.

For example at t=64, ε=61/62 and δ=3843/62, a counterexample needs at least 3,073 active neurons. We supply one on 33,566,681,630 vertices. The whole gap between the lower and upper bounds remains open here.

The last section gives a separate obstruction for the graph construction from [desk #2395](https://github.com/woud420/left-to-solve-biology/tree/5723164d36115a7aad8eba7fb97c6001aa541299/evidence/ctln-target-free-clique-smallest-counterexample/woud420-16) when its original frequencies are kept fixed. In that case the exponent five is necessary. This complements the existence results of [PR 281](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/281) and [PR 283](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/283).

The reported interval [1,1] answers the separate existence question at $(ε,δ)=(1/4,1/2)$ with θ = 1 via an exact 138-vertex full-support example. Much smaller standard examples are known, including [PR 54](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/54). The new results concern the minimum size as the weights vary.

## From positive support to a missing directed cycle

Write $A_{ij}=1$ for a missing arc $j\to i$ with $i\ne j$, and zero otherwise. With $J$ the all-ones matrix,
$$
 (I-W)/\varepsilon=I+tH,\qquad H=A+J/b.
$$
At a positive equilibrium $(I+tA)x$ is a constant vector, necessarily strictly positive. Rescale to $(I+tA)y=\mathbf1$. A zero row of $A$ gives $y_i=1$, precluding any nonzero entry in column $i$ because $t>1$. Thus such vertices are isolated. The $a>0$ remaining vertices all have an incoming missing arc. In particular there is a missing directed cycle, and $A^j\mathbf1$ has entries at least 1 at those $a$ vertices for every integer $j\ge1$.

Let $\rho$ be the Perron eigenvalue of $H$. Since $H>A$ entrywise, $\rho>\rho(A)\ge1$. Write $z=n/b$. The Perron equation and the geometric series give
$$
 1=b^{-1}\mathbf1^T(\rho I-A)^{-1}\mathbf1,
 \qquad \rho\ge z+\frac{a}{b(\rho-1)}.
$$
Let $p$ count nonzero eigenvalues with algebraic multiplicities, and $k=p-1$. Since $\operatorname{rank}H\le a+1$, one has $k\le a$. Stability gives $\Re\lambda>-1/t$ for every eigenvalue of $H$, so $\rho\le z+k/t$ by the trace. The preceding lower bound implies $k>0$ and hence $\rho<z+k/t$. Now $\rho-1>at/(bk)\ge t/b$, giving $n>t+(b/t)(t-k)$. If $n\le t$ then $k\le n-1<t$, a contradiction. This proves the first assertion.

## Two spectral inequalities

Write the nonzero eigenvalues as $x_i+iy_i$ with $x_1=\rho$. The sum of the negative parts of all real parts is at most $k/t$, so
$$
 \sum_i|x_i|\le z+2k/t,\qquad
 \sum_i x_i^2\le(z+k/t)^2+k/t^2.
$$
Entrywise nonnegativity gives $\operatorname{tr}(H^2)\ge\operatorname{tr}((J/b)^2)=z^2$, whence
$$
 \sum_i y_i^2\le 2zk/t+pk/t^2.
$$
For $b=P/Q$ in lowest terms, multilinearity in columns shows every coefficient of $\det(XI-H)$ lies in $P^{-1}\mathbb Z$. Terms selecting at least two columns of $J$ vanish. The coefficient of $X^{n-p}$ therefore gives $\prod_i|\lambda_i|\ge1/P$.

For $z\le1$, $\rho>1$ implies $\sum_{i>1}|x_i|\le 2k/t$. Arithmetic-geometric mean and Cauchy-Schwarz then give
$$
 (P\rho)^{-1/k}\le\frac1k\sum_{i>1}|\lambda_i|
 \le 2/t+\sqrt{2/t+p/t^2}. \tag{1}
$$
Also $\log(x^2+y^2)\le 2|x|+y^2-1$ for $x^2+y^2>0$. For $u=x^2$, maximize $\log(u+y^2)-y^2$ in $y^2\ge0$. The maximum is $u-1$ if $u\le1$ and $\log u$ otherwise, each at most $2\sqrt u-1$. Summation yields, for $z\le1$,
$$
 p(1-6/t-p/t^2)\le 2\log P+2. \tag{2}
$$

## Finite quadratic obstruction

Suppose $t(t-3)\le b<t(t-2)$, $b$ integral, and $n\le t^2-16t$. Then $n>t$ forces $t>17$. Since $z\le1-13/(t-3)$, the trace bound gives $k>13t/(t-3)>13$, so $p\ge15$.

If $p\le2t$, then $\rho<3$ and (1) gives
$$
 (3t^2)^{-1/14}\le 2/t+2/\sqrt t<(5/2)/\sqrt t.
$$
This is impossible since $17^5>3(5/2)^{14}$.

Otherwise $2t<p\le t^2-16t$, so $t>18$. By concavity the left side of (2) is at least the minimum of $2t-16$ and $10(t-16)$, hence at least $2t-16$. But $2t-16>4\log t+2$ for $t\ge18$, by evaluation at 18 and differentiation. For the starting inequality use $\log 18<3$, since the sum through degree five for $e^3$ exceeds 18. This contradicts (2), proving the second assertion.

## Rational sequences

If the third assertion failed, a subsequence would satisfy $n\le(1-\eta)\min\{b,t^2\}$ for a fixed $\eta>0$. Thus $z\le1-\eta$ and $p>\eta t$ by the trace bound. The left side of (2) is at least $p(\eta-6/t)$, which eventually exceeds $2\log P+2=o(t)$. This is a contradiction.

## Finite upper witnesses

Here is the graph and a self-contained calculation of its small characteristic polynomial. The chain design and notation are adapted from #2395. The new frequencies in these finite tests are deliberately smaller than the frequencies of its general theorem.

In all tests m=t is integral. Take a_j=floor(L²/j²), j=1,…,m. Set S=Σ a_j. Use these parameters.

| t | s | L² | Final class size M |
|---|---|---|---|
| 3 | 3 | 9 | 80 |
| 4,…,32 | 1/(t−3) | 16t² | 1000t⁴ |
| 33,…,40 and 48,56,64 | 1/(t−3) | 24t² | 2000t⁴ |

For h,i in {1,…,m} with h ≠ i choose b_(h,i) by rounding a_i/m up or down so that the sum over h ≠ i differs from (m−1)a_i/m by at most 1/2. Round that total to nearest, breaking ties upward, start with all floors and raise the first few entries in increasing h to attain it.

Make a list of pairs (j,k). In increasing order of j with 4j² ≤ m, use floor(m/(4j²)) pairs starting with j. Assign the second indices k = m,m−1,… in order without reuse. Their number p is less than m/2, so k > m/2 and k ≥ 2j. In particular a_k ≤ a_j/4. For such a pair define

    r_(j,k) = ceil((a_j−a_k)/(16m)),    α_(j,k) = r_(j,k)/(a_j−a_k).

Start with all directed edges between distinct neurons. The weights are determined by ε=1/(s+1), δ=(t−1)/(s+1) and the CTLN rule in the problem. Describe only the deleted arcs, specifying their sources at each target.

* Take a root 0 and m+1 chains indexed by h = 0,…,m. In chain h take each i from m down to 1 except i = h. At that level take a single A_(h,i) and a class V_(h,i) of size a_i. At A delete the arcs from the root and from all V vertices at larger indices in this chain. At each V delete the arc from its own A.
* For each pair (j,k) take an additional chain omitting both j and k, with exactly the same deletion rule. Include an extra level 0 at the end of this chain, with one A and one V. Its anchor loses the arcs from the root and all earlier V in this chain. Call the level-zero V the output of that pair.
* Take classes W_i of sizes a_i. Each member loses the arc from A_(0,i). In addition, for each h > 0 and i ≠ h select the first b_(h,i) members of V_(h,i). List these sources in lexicographic order by (h,i,member). Append r_(j,k) occurrences of each pair output in pair order. Going cyclically through W_1 in order, place one deleted arc from each listed source to the next target. The program checks there are fewer than 3a_1 entries. Each target gets at most three extra deletions. The occurrences of a single output are consecutive and number at most a_1, so no arc is repeated.
* At the root delete all arcs from W. In a final class of size M filling out the prescribed order, delete just the arc from the root at each member.

These are loopless deletions and they witness a nonclique. There are B = m² + p(m−1) < 2m² anchors A. The core (everything except the final class) has size

    1 + B + (m+1)S + Σ_pairs (S − a_j − a_k + 1).

## Elimination and the equilibrium

Let N be the matrix of deleted arcs, with sources in columns. All matrices here act on individual vertices. Use 1 for the all-ones column and e₀ for the root basis vector. Then

    D₀ = N − 1 e₀ᵀ,   K = (I−W)/ε = I + tD₀ + 1(s 1ᵀ + t e₀ᵀ).

Here W in I−W is the CTLN weight matrix. For a complex variable z put y = z² and define

    E = Π_j (1+a_j y),   E_h = Π_{j≠h}(1+a_j y),   E_0 = E,
    P_(h,i) = Π_{j>i, j≠h}(1+a_j y),
    T_(j,k) = E/[(1+a_j y)(1+a_k y)],
    F₀ = 1 + y Σ_{h>0, i≠h} b_(h,i) P_(h,i),
    F = F₀ + y Σ_pairs r_(j,k) T_(j,k),   Q = E − z F.

For a pair chain read P as omitting both designated indices, so its level-zero product is T. Write P without indices when referring to the product at any anchor.

Eliminate all coordinates except the root in (I+zD₀)v = 1. These equations are triangular with unit diagonal. With u = 1+zv₀−z one obtains

    v_final = 1,   v_V(h,i) = u P_(h,i),   v_A(h,i) = 1 − u(P_(h,i)−1)/z.

Indeed P_(h,i)−1 = y Σ_{j>i, j≠h} a_j P_(h,j) by telescoping. The same identity starting at 0 gives E_h−1. At W_i the value starts at u P_(0,i) and loses z u P_(h,j) per extra deletion from V_(h,j). Therefore

    Σ_W v = u[(E−1) − z(F−1)]/z² = u(Q−1+z)/z².

In the root equation (1−z)v₀ + z Σ_W v = 1 the coefficient of v₀ is Q. Thus det(I+zD₀) = Q and when Q ≠ 0,

    u = (1−z+z²)/Q,    v₀ = 1 + (u−1)/z.

The expressions with removable singularities at zero are read by continuity.


At z=t the checker reconstructs v using these formulas. It computes the activity

    x* = (s+1) v / (1 + s 1ᵀv + t v₀),

checks every component is positive and substitutes into the individual equations Kx*=(s+1)1. The program represents the graph exactly by splitting W_1 at each source-block boundary modulo a_1. Within each resulting interval all incoming counts by class are equal. This suffices to check the equations for every vertex. The support contains every vertex, hence no outside inequalities remain. The deleted arcs from W to the root directly witness a nonclique.

## A characteristic polynomial of degree 2m+1

For x=(1+λ)/t and z=1/x let b=t/s and U=M+B+1+b. In this calculation b without indices means the parameter ratio throughout.

    D = [2(E−1) + Σ_{j=1}^m (E_j−1) + Σ_pairs (T−1)]/y + Σ_pairs T,
    C = [F−1 + Σ_anchors (P−1) + (1+b)(E−1)]/y.

Both have degree at most m−1. The determinant lemma applied to (1+λ)(I+zD₀) gives

    G = (1+λ) det(λI+K) / [s (1+λ)^n E]
      = (Q/E) [bx + Σ_all v + b v₀]
      = M+B + bx + (1+b)z + F/E − U z F/E + (1−z+y)(D−z C)/E.

For the last equality, the V and W sum is u[D−x(F−1)] by telescoping, including one uT for each pair output. The anchors sum to B − xu Σ(P−1). Substitute v₀ = 1+x(u−1) and uQ = 1−z+y. These are identities of rational functions, so the last line is valid even if Q vanishes.


Multiply G by ∏(x²+a_j)=x^(2m)E. The result is

    P(x) = det(λI+K) / [s t^(n−1) x^(n−1−2m)].

The routine polynomial builds P in descending order by expanding the displayed terms of E G with z=1/x. The possible x⁻¹ term cancels because the leading coefficient of C is (1+b) times that of E. The code checks this cancellation and the first two coefficients b,n. The omitted eigenvalues of −K are all −1. For the rest, translate computes the integer coefficients of t^(2m+1)P((λ+1)/t), whose roots must be strictly in the left half-plane. The Routh array starts with alternating descending coefficients in its first two rows. Each new row is computed by the usual two-row elimination multiplied by the current positive pivot, then divided by the positive gcd of the row. Thus only positive row rescalings are used. Every first entry must be strictly positive. This proves strict stability by the Routh–Hurwitz criterion, and ε>0 preserves the sign of the real parts.

At t=3 and 4 a second calculation constructs the characteristic polynomial by Newton trace identities on the full class quotient. One application of K−I makes each V class constant and a second makes all classes constant, so only zero eigenvalues are lost for K−I in this quotient. The code compares the polynomial coefficients after accounting for those zeros and also checks the leading Hurwitz determinants by fraction-free elimination. All computations use Python integers and fractions. Run python3 -I run.py with assertions enabled.

## Why the original construction has exponent five

The following argument concerns [candidate #2395 at its exact revision](https://github.com/woud420/left-to-solve-biology/tree/5723164d36115a7aad8eba7fb97c6001aa541299/evidence/ctln-target-free-clique-smallest-counterexample/woud420-16). Keep the frequencies, rounding rule, transfers and core of that construction fixed. Only the size M of its last class may vary.

**Claim.** On the legal sequence t=m, s=1/(m−3), m≥6 integral, stability requires n > (2/5)m⁵. In fact every sequence of stable instances on these parameters satisfies

    liminf n/m⁵ ≥ 8192.

Together with the sufficient order in #2395, this makes exponent 5 sharp for that construction uniformly in the legal weights. Other graphs, including variants with different frequencies or transfers, are outside the claim.

### A necessary inequality at finite order

Use the notation of #2395, in particular b=t/s=m(m−3), L²=64m³ and a_j=floor(L²/j²). Legality follows from s(t−2)>1. Write S=Σ a_j. Let K be the scaled negative active Jacobian, and put x=(1+λ)/t. The same determinant calculation as above gives a real polynomial

    P(x) = G(x) Π_j (x²+a_j)
         = det(λI+K) / [s t^(n−1) x^(n−1−2m)].

The displayed identity holds by rational continuation, including cancellation at zero. Thus stability implies that P(X+1/m) is strictly Hurwitz. The degree of P is 2m+1 and its leading coefficient b is positive.

Recall that E(y)=Π_j(1+a_j y), E_j=E/(1+a_j y), and F=Σ μ_j E_j, D=Σ c_j E_j, C=Σ d_j E_j, with all derivatives below taken in y. The constant A in the pole expansion is exactly n, since D(0) counts the V and W vertices and n=M+B+1+D(0) with B the number of anchors. Write

    P(x) = b x^(2m+1) + n x^(2m) + c x^(2m−1) + d x^(2m−2) + …

For clarity we recall the partial fractions from #2395.

Expand D = Σ c_j E_j and C = Σ d_j E_j by interpolation. Write σ_j = E_j(−1/a_j) and ω_j = √a_j. The leading coefficient in C gives Σ d_j/a_j = 1+b. Therefore the apparent pole at x = 0 cancels. With A = M+B+1+D(0) = n ≥ U (since D(0) ≥ S > b), partial fractions give

    G = A + bx + Σ_{j,τ=±1} (−e_j + τ i f_j)/(x−τ i ω_j),
    2 e_j = U μ_j + c_j + d_j(1−1/a_j),
    2 ω_j f_j = a_j(μ_j+c_j) − c_j − d_j.

Here and below the sum means both signs for each j. These formulas follow by combining opposite poles over x²+a_j.

Pairing opposite poles gives

    c = bS − Σ 2e_j = bS − n + 1 − C(0),
    d = nS − Σ 2ω_j f_j = (M+B)S + D′(0)+F′(0)+D(0)+C(0).

Indeed Σ μ_j=1, Σ d_j/a_j=1+b, and the formulas for 2e_j and 2ω_j f_j give these identities using Σ a_j μ_j=S−F′(0) and Σ a_j c_j=S D(0)−D′(0).

The original combinatorial formulas have nonnegative coefficients. In particular C(0)≥(1+b)S and c≤−n+1. In D′(0), the terms 2(E−1)/y and Σ(E_j−1)/y together contribute m times the coefficient of y² in E, since every two-element subset avoids exactly m−2 indices. Consequently

    d ≥ MS + m a₁ a₂ ≥ MS + m S²/16 ≥ nS/32.

Here a₂=a₁/4, S<2a₁, and n≤M+2mS. This last bound follows from the core count in #2395 since there are fewer than m/2 transfers, B<2m² and S≥64m³.

Write b,A₁,A₂,A₃ for the first four descending coefficients of P(X+1/m). By translation,

    A₁ = n+(2+1/m)b ≤ n+3b,
    A₂ = c+2n+(2+1/m)b ≤ n+1+3b,
    A₃ ≥ d+(2m−1)c/m.

Hurwitz stability implies A₂>0, hence c>−2n−3b. It follows that A₃>nS/32−4n−6b≥nS/40, using b<m², n≥mS and S≥64m³. The second Hurwitz determinant then yields

    2n² > A₁ A₂ > b A₃ ≥ b n S/40.

Thus n>b S/80 ≥ (2/5)m⁵ as claimed.

### The isolated first pole

For the stronger assertion, take any subsequence with n/m⁵ tending to a finite limit κ. The finite bound gives κ>0. We compute the location of one zero to within o(1).

At y₁=−1/a₁ the value σ₁=E₁(y₁) tends to 1/2. Indeed, replacing a_j/a₁ by 1/j² changes the product by at most m/a₁, since each factor lies in [0,1]. The unrounded product is (m+1)/(2m).

The pre-transfer weight ρ₁ is O(1/m). Exactly floor(m/4) transfers leave index 1, each of size 1/(16m)+O(m⁻³), as its recipient k>m/2 has a_k=O(m). None enter. Hence μ₁→−1/64.

At the same point the sum over anchors of 1−P_(h,i)(y₁) is O(m log m). For each i≥1 each deficit is at most Σ_{j>i} j⁻² ≤ 1/i by the elementary product bound. There are O(m) chains and O(m) extra level-zero terms, each with deficit at most one. Since F(y₁)=μ₁ σ₁ and E(y₁)=0, the defining formula for C gives

    d₁ = C(y₁)/σ₁ = (a₁/σ₁) [b+2−F(y₁)+Σ_anchors(1−P_(h,i)(y₁))]
       = (128+o(1))m⁵.

By the residue bounds of #2395, c₁=O(m⁴), f₁=O(m^(11/2)), Σ_{j,±}|e_j|=O(m⁵), and Σ_{j,±}|f_j|=O(m L³). These size estimates here follow directly from |c_j|≤10m a_j, |d_j|≤20m²a_j, Σ|μ_j|≤9/8, n=Θ(m⁵) and the residue formulas. They require no assumption on a sufficient value of M. Since U=n+O(m⁴),

    e₁/n → 64/κ − 1/128.

Let R(x) be G(x) with the pole term (−e₁+i f₁)/(x−iL) removed. On |x−iL|≤L/4 all other poles are at least L/4 away, since ω₂=L/2. Uniformly on this disk,

    R(x)−n = O(bL + (m⁵+mL³)/L) = O(m⁴).

Define x₀=iL+(e₁−i f₁)/n, so |x₀−iL|=O(√m). On the circle |x−x₀|=m^(−1/4), for all sufficiently large m,

    (x−iL)G(x) = n(x−x₀) + (x−iL)(R(x)−n).

The first term has modulus Θ(m^(19/4)) and the second is O(m^(9/2)). Rouché's theorem gives a zero of (x−iL)G inside this circle. It is a zero of P because the remaining factors multiplying (x−iL)G are polynomials. The real part of this zero tends to 64/κ−1/128. Stability requires its real part below 1/m, so κ≥8192. The argument applies to every finite subsequential limit and proves the stated liminf.


The final obstruction uses the analytic estimates proved in the linked #2395. The finite witnesses and the bounds for arbitrary graphs in this note are independent of those estimates.
