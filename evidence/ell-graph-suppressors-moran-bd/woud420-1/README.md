# Uniform size dependence of selection suppression on ℓ-graphs

I use uniform initial placement and Birth–death updating. Write $N=2n+2$, $r>1$, $q=1/r$, $s=r-1$, $x=1/n$. Set
$$
 A(s)=\frac{3s}{(1+4s)(3+4s)},\qquad
 J_N(q)=\frac{\sum_{i=0}^{N-2}(i+1)q^i}{(\sum_{i=0}^{N-1}q^i)^2}.
$$

**Finite certificate.** The program computes the exact rational fixation functions at every even order from 6 through 64 and checks strict suppression by coefficient positivity. This is the endpoint recorded in the interval. The computations include a separate labeled-chain check at every order through 14.

**Uniform estimate.** As $n\to\infty$, with an absolute implied constant independent of the fitness,
$$
 \Phi_0(r)-\Phi_{\ell_N}(r)
 =\frac{3(r-1)}{n^2 r(4r-3)(4r-1)}\,J_N(1/r)\,(1+O(1/n))
 \qquad\text{for all }1<r<\infty.                         \tag{1}
$$
Here $\Phi_0=(1-q)/(1-q^N)$ is the well-mixed probability. This is a separate argument with polynomial identities checked in the same run. It includes arbitrarily weak selection, moving fitness on the scale $1/N$, fixed fitness and arbitrarily large fitness. For fixed $r$ the leading coefficient agrees with [green87945, PR 289](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/289). The factor $J_N$ is essential for a uniform estimate.

In fact if $N(r-1)\to z$ with $0<z<\infty$, then $J_N$ tends to
$$
 \frac{1-(1+z)e^{-z}}{(1-e^{-z})^2}.
$$
For $N(r-1)\to0$ it tends to $1/2$, directly from the two sums, and for $N(r-1)\to\infty$ it tends to 1. These follow also from
$$
 J_N=\frac{1-q^N-Ns q^N}{(1-q^N)^2}.
$$
In particular the right derivative at neutrality of the suppression gap is $(1+O(1/n))/(2n^2)$. The derivative exists by the finite linear system below. For all the parameters we use
$$
 (N-1)/(2N)\le J_N\le1.
$$
Indeed $J_N$ is the probability that two independent draws from $0,\ldots,N-1$ with probabilities proportional to $q^i$ sum to at most $N-2$. Each draw is stochastically at most a uniform draw.

## Chain and finite calculation

The two core halves form one clique. Each tip joins its own half of size $n$ and the other tip. Use counts $i,j$ in the halves and tip bits $a,b$. Permutations within each half and simultaneous exchange of the halves and their tips preserve the transition probabilities. Take the first representative in tuple order, sort by total count $k=i+j+a+b$, then omit the empty and full states. There are $(n+1)(2n+3)-2$ transient orbits.

The rate of replacing a neighbor is the parent's fitness divided by its degree, omitting a common normalization by total fitness. Further multiply all rates by $2n(n+1)$. Write $m=i+j$. For the first half and its tip the rates of increasing and decreasing the coordinates, with the fitness factor $r$ on increases suppressed, are

| Coordinate | Increase | Decrease |
|---|---|---|
| $i$ | $(n-i)((n+1)m+2na)$ | $i((n+1)(2n-m)+2n(1-a))$ |
| $a$ | $(1-a)((n+1)i+2nb)$ | $a((n+1)(n-i)+2n(1-b))$ |

Use the swapped formulas for the other two. Multiplication by the number of targets of the opposite type already excludes self-replacement. Divide each row by its own gcd. Write $L$ for total decreases on the diagonal minus the transient decrease matrix, $U$ likewise for increases, and $b_*$ for the column of unweighted rates to full fixation. For the fixation vector $f$ the first-step equations read
$$
 (L+rU)f=r b_*.
$$
From each transient state there is a path of strictly positive rates to absorption on the connected graph. Thus this finite system is nonsingular for every $r>0$. With $C$ denoting complementation of the mutant set, the code checks $CLC=U$, $U\mathbf1=b_*$, $L\mathbf1=Cb_*$ and the triangular order directly.

### Exact proof after the proposal

Take a proposed integer polynomial $Q$ of odd degree $d=2h+1$, palindromic with positive constant term. Construct the polynomial vector $F$ by $F_0=0$ and
$$
 LF_j=b_* Q_{j-1}-U F_{j-1}\qquad(1\le j\le h),
$$
where indices denote ascending coefficients. This is forward substitution. If any division has remainder, scale $Q$ and all retained coefficients by a common integer to make it exact. Values already used in earlier equations are understood to scale too, by homogeneity. Put $F_{d-j}=Q_j\mathbf1-CF_j$. By the three identities just checked the residual at index $d+1-j$ is $-C$ times the residual at $j$. Explicitly check the remaining equation at $h+1$ in every row. This proves $(L+rU)F=rb_*Q$ as an integer polynomial identity.

With subscripts $c,t$ denoting a singleton in the core or at a tip, respectively, the exact answer is $P/W$ with $P=nF_c+F_t$, $W=(n+1)Q$. The program computes every coefficient of both. It applies Horner translation by one to $W$ and
$$
 G=r^{N-1}W-(1+r+\cdots+r^{N-1})P.
$$
All coefficients of $W(1+s)$ must be strictly positive. The constant term of $G(1+s)$ must vanish, all coefficients must be nonnegative and at least one must be positive. Hence $Q$ has no positive-fitness zero in the range at issue and the suppression gap is strictly positive for every $s>0$.

### Finding the denominator

This part can fail to find a polynomial but cannot certify a false one. I used the two-sided Krylov method of PR 289 and the sum-of-shifts recurrence of [pankajarm, PR 322](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/322). Since $T=-L^{-1}U$ satisfies $CTC=T^{-1}$, symmetric start and observation vectors give identical moments at exponents $j,-j$. The calculation uses one observation per step. To convert to moments of $T+T^{-1}$, replace each row by the sum of its two neighbors, reflecting at index zero. Keep the zero entry at each iteration.

With $d$ provisionally set to the number of transient orbits minus $n$, take $d+1$ observations. Run the generic-discrepancy Berlekamp–Massey recurrence for many prime moduli in parallel. Drop moduli with zero discrepancies. Multiply the recurrence coefficients by $\det L$, reconstruct centered integers by the Chinese remainder theorem, and for the resulting polynomial $H$ of degree $h+1$ try the primitive part of
$$
 z^{h+1}H(z+z^{-1})/(1+z).
$$
The degree guess, modular products, floating point matrix multiplications and recurrence are all outside the correctness argument. Even numerical errors in these operations can only mean the returned integers have to be rejected by the subsequent checks.

### Cross-check from labeled configurations

Through $N=14$, the checker independently constructs adjacency sets, enumerates every labeled mutant subset and counts opposite-type parent–target pairs from scratch. It checks equality of aggregated rows within each orbit before compressing this second system. At three seeded random rational fitnesses per order it solves by fraction-free elimination and rational back substitution, verifies the equations for the lifted solution and compares its uniform singleton average to $P/W$. This uses no proposed denominator.

## Proof of the uniform estimate

### Generator and polynomial witness

Use the rates of the table divided by $n^2$ **before** gcd normalization. Denote the upward and downward rates for coordinate $g$ by $U_g,D_g$ without fitness. E.g. the core rates are $(1-xi)((1+x)m+2a)$ and $i((1+x)(2-xm)+2x(1-a))$. This fixes a continuous-time scale, which does not change absorption probabilities. Let $\mathcal L$ have rates $rU_g,D_g$, and set $H=q^k B$. Its drift divided by $q^k$ is
$$
 \mathcal D B=\sum_g U_g(B^+_g-rB)+D_g(rB^-_g-B),       \tag{2}
$$
using the neighboring values on an increase and decrease, respectively.

I give a witness $B$ of the form
$$
 B=\sum_{0\le u+v\le d\le5} x^d m^u h^v
       \frac{P_{duvab}(s)}{D(s)}, \qquad h=i-j.
$$
All numerator degrees are at most 60. The denominator has degree 60 with every coefficient positive. The code stores it and the integer numerator lists, in ascending degree, as Base85 of an XZ stream containing JSON. A row contains $d,u,v,a,b$ and its list. Swapping the tips changes the sign of the terms with odd $v$. Missing entries are zero. The code reconstructs 175 entries.

For discovery I expanded (2) at $x=0$ through degree five. Starting with value one at the empty state, solve each order in $x$ by descending degree in $m,h$, then increasing tip count. The diagonal on these monomials at $x=0$ is $-2su-2rv-(2r-1)(a+b)$, so the constant at the empty state fixes the one free entry. Clearing denominators gives the table. This extends the fixed-fitness expansion in PR 289. To check it, the code expands twice (2) exactly with integer coefficients, using $2i=m+h$, $2j=m-h$ and the binomial theorem for shifts. It verifies the following facts directly.

1. $B=1$ at the empty state. At $s=0$ it is identically 1. The numerator of each $m^u h^v$ term vanishes to order at least $u+v$ at $s=0$.
2. In $D\mathcal D B$ all terms have $x$-degree 6 or 7. Each monomial $m^u h^v$ has $u+v\le6$ and its coefficient in $s$ has degree at most 61 and vanishes to order at least $\max(1,u+v)$ at zero.
3. Write $\alpha=(B_c+x B_t)/(1+x)-1$, $\beta=B_{\rm full}-1$. The coefficients of $1,x$ in $(1+x)\alpha$ vanish, and the coefficient of $x^2$ is $A(s)$. Those of $x^3,x^4,x^5$ are rational with denominator $D$, zero constant term and numerator degree at most 59. The remaining $x^6$ term is zero at $s=0$ and has numerator degree at most 60.
4. At neutrality $\partial_s B=C(x)m+T(x)(a+b)$ with polynomial coefficients satisfying $(1+x)(T-1)=2(C-1)+O(x^6)$ by coefficient comparison. In $\beta$ the coefficient of $s^2$ at $x=0$ is zero, using $m=2/x,h=0$. This substitution creates no negative powers of $x$.

In all estimates below constants are absolute. Only large $n$ is needed. Rational functions with the displayed positive denominator and bounded numerator degree are uniformly controlled on $0\le s\le1$, including all fixed-order derivatives. For $s\ge1$ the same control follows after dividing numerator and denominator by $s^{60}$, with an extra factor $1/s$ when the numerator degree is at most 59.

### Absorption error

Use $W_*$ equal to the sum of the weights $w_v=2n/\deg(v)\in[1,2]$ of all current mutants. For a cut edge from mutant $u$ to resident $v$, the contributions to $\mathcal L W_*$ from the two orientations sum to $(n+1)s w_u w_v/n^2\ge0$. For $W_*^2$ the corresponding contribution is at least $(n+1)r/n^2$ from the squared increments alone. Every transient cut has at least $n$ edges. A split core already has $2n-1$ or more, and otherwise an opposite tip supplies $n$. Hence $\mathcal L W_*^2\ge r$. The stopped generator identity and $W_*\le 2N$ give mean absorption time at most $4N^2/r$.

For $0<s\le1$ make a small correction, replacing $B$ by
$$
 B + s\,[1+2(C-1)/(1+x)-T]\,(a+b).
$$
Use the same letters for the corrected quantities from now on. The change is $O(x^6s)$. The linear coefficient of $H$ at $s=0$ is now $(C-1)W_*$, since $W_*=m+2(a+b)/(1+x)$. This coefficient is harmonic at neutrality. Thus the drift vanishes to order two in $s$. More explicitly, the correction contributes a linear and a quadratic term to (2). Its quadratic coefficient is $O(x^6(1+m))$ by the rates. The linear term cancels the old linear term exactly. By fact 2, $|h|\le m$ and $q^k\le e^{-sm/2}$, we have
$$
 |\mathcal L H|\le
 C_0 x^6 s^2(1+m)^2(1+sm)^4 e^{-sm/2}
 \le C_1 x^6\min(n^2s^2,1).
$$
Indeed the terms of count degree at most two after removing the linear term are $O(s^2)$ in their coefficients. Higher degrees $j$ supply $O(s^j)$.

For $s>1$ use the uncorrected table except at the two singleton types. For $k\ge2$ fact 2 gives $|\mathcal L H|\le C_2 x^6/r$ since $(1+k)^6 r^{2-k}$ is bounded for $r\ge2$. At $k=1$ set $H$ equal to its exact first-step average with the given neighbors. This makes the drift there zero. The old drift was $O(x^6)$ and the total jump rate is at least a constant times $r$, so $H$ changes by $O(x^6/r)$. Only losses from $k=2$ can now affect the other drift bounds, and those rates are uniformly bounded. Thus the same $O(x^6/r)$ bound holds everywhere.

In either case let $E$ be the expectation at absorption minus the expectation under uniform single-mutant initialization. Integrating the drift gives
$$
 |E|\lesssim
 \begin{cases}
 x^4\min(n^2s^2,1),&0<s\le1,\\
 x^4/r^2,&s>1 .
 \end{cases}                                               \tag{3}
$$

### The boundary terms, including the cancellation at neutrality

Write $d_0=1-q^N$ and $\phi_0=sq/d_0$. The initial expectation is $q(1+\alpha)$ and the final one is $1-\Phi_{\ell_N}(d_0-q^N\beta)$. Solving gives
$$
 \Phi_0-\Phi_{\ell_N}
 =\frac{q\alpha-\phi_0 q^N\beta+E}{d_0-q^N\beta}.        \tag{4}
$$

First let $0<s\le1$ and put $a(x)=\partial_s\alpha|_{s=0}$. The linear coefficient in the corrected $B$ is additive over mutants. Hence $\partial_s\beta|_{s=0}=N a(x)$ **exactly**. From facts 3 and 4 and the correction,
$$
 \begin{split}
 a(x)&=x^2+O(x^3),\\
 \alpha&=a(x) A(s)+O(x^3 s^2),\\
 \beta&=N a(x) A(s)+O(xs^2+s^3).
 \end{split}                                               \tag{5}
$$
For the second line, subtract the displayed main term. All coefficients through order two in $x$ cancel identically, and the value and first derivative at $s=0$ vanish since $A'(0)=1$. For the third, use the same value and derivative cancellation. The second-order coefficient is $O(x)$ by the vanishing at $x=0$ in fact 4 and $Na=O(x)$. The third derivatives are uniformly bounded.

Here $d_0$ is comparable to $\min(ns,1)$ and $q^N\le e^{-ns}$, since $N=2n+2$ and $\log(1+s)\ge s/2$. It follows that $q^N\beta/d_0=O(x^2)$. Substitute (5) into (4). With denominator $d_0$, the main terms give $q a(x) A(s) J_N$. The two remainders are bounded by an absolute constant times
$$
 x^3s^2/d_0 + s e^{-ns}(xs^2+s^3)/d_0^2 = O(x^3 s).
$$
For $ns\le1$ substitute $d_0\gtrsim ns$ directly. For $ns\ge1$ use boundedness of each fixed power of $ns$ times $e^{-ns}$. Equation (3) gives $|E|/d_0=O(x^3s)$ by the same split. Restoring the denominator changes the result by a relative $O(x^2)$. Therefore
$$
 \Phi_0-\Phi_{\ell_N}=q x^2 A(s)J_N+O(x^3 s).
$$

For $s>1$ the full-state $B$ stays bounded, by $u+v\le d$ and the degrees of its coefficients. Here $d_0$ is bounded away from zero, $q^N=O(x^j/r^2)$ for any fixed $j$ and $J_N=1+O(x)$. We need
$$
 \alpha=x^2 A(s)+O(x^3/r).
$$
The terms through $x^5$ in fact 3 suffice except for the last $x^6$ term and the adjustment at singletons. To see their combined effect put $z=1/r\in[0,1/2]$. In $B$, the adjustment at a singleton equals its uncorrected (2) divided by $r\sum_g U_g+\sum_g D_g$. By fact 2, after multiplication of numerator and denominator by $z$, it is $x^6$ times a rational function smooth with uniformly bounded first $z$ derivative on this compact range for $0\le x\le1/2$. Indeed $z^{60}D(1/z-1)$ has no zero there and the singleton total up rate is $2(1+x)$. The same smoothness holds after stripping $x^6$ off the last term in fact 3.

At $z=0$ the first-step-adjusted singleton $B$ is exactly the ratio of the total decrease rate to the total increase rate. All neighbors reached by an increase have bounded $B$ and contribute zero in this limit. For core and tip these two ratios are
$$
 \frac{2+3x-x^2}{2+2x},\qquad \frac{1+3x}{2+2x}.
$$
Their uniform average is one. Thus the combined remaining term in $\alpha$ vanishes at zero, and is $O(x^6 z)$ by its derivative bound. The needed estimate follows, including division by $1+x$. Equation (4) and (3) now give error $O(x^3/r^2)$ in this range. Since $qA(s)$ is comparable to $s$ in the first range and $1/r^2$ in the second, the positive lower bound on $J_N$ completes (1).

## Reproduction and credit

Use Python 3.12 with NumPy and assertions enabled. Run `python3 -I run.py` for the complete finite interval and polynomial identity tests. Run `python3 -I run.py --polynomials 14` to print ascending numerator and denominator coefficients for a single order, replacing 14 with any even order from 6 through 64. Large arrays are intended for local use. Only the default mode runs the whole check.

The graph and question are due to [Alcalde Cuesta, González Sequeiros and Lozano Rojo](https://pmc.ncbi.nlm.nih.gov/articles/PMC5503266/). The finite method builds on [PR 21](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/21), [PR 162](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/162), [PR 207](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/207), [PR 265](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/265), PR 289 and PR 322 above. The last of these gives explicit functions through order 58. For previous all-orders sign arguments see [PR 97](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/97) and PR 162, also desk #328 and review #348. The new result about the gap uses the fixed-fitness calculation of PR 289 as its starting point. The order-five witness, uniform error analysis and transition factor near neutrality are developed here. Neither the all-orders sign proofs nor any previous numerical output is assumed by this replay. Developed with OpenAI Codex. Adapted material is shared under [CC BY-SA 4.0](https://creativecommons.org/licenses/by-sa/4.0/).
