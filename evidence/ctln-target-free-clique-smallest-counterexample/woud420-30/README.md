# Symmetry forces at least 22 vertices at standard CTLN weights

A **uniform** counterexample has equal positive activities. A **regular** one has constant indegree and outdegree on the support graph. We count vertices in that induced graph. Its automorphism group moves a vertex if at least one automorphism moves it. The number of vertices moved by the group is thus the sum of the sizes of its nonsingleton orbits.

Write $t=1+\delta/\varepsilon$ and $s=1/\varepsilon-1$. The legal range is $t>2,\ s>1/(t-2)$. All results at a given ratio hold for **every** legal real $s$.

**Theorem 1.** At $t\ge3$, if a uniform counterexample has order $n\le21$, its automorphism group has at least 17 orbits. Consequently it moves at most $2(n-17)\le8$ vertices. At every $3\le t\le33/10$, order **22** is the exact minimum among uniform examples with at least nine vertices moved. One graph attaining it has an automorphism moving 21 vertices.

Here and below a factor bound $h$ means every irreducible factor over $\mathbb Q$ of the characteristic polynomial of the **missing** adjacency has degree at most $h$. Multiplicities are unrestricted.

**Theorem 2.** The following are exact minima among uniform examples with the given factor bound.

| Ratio | Factor bound | Minimum |
|---|---:|---:|
| $3\le t\le33/10$ | 9 | 22 |
| $16/5\le t\le33/10$ | 12 | 22 |
| $t=37/10$ | 12 | 29 |

At $t=37/10$ with bound 12, the regular minimum is between 33 and 35, and is exactly **35** if the missing degree is seven.

**Theorem 3.** Even without any factor or symmetry bound, a uniform example at $t\ge37/10$ requires at least 24 vertices. We give single graphs realizing the following upper bounds for every ratio in the respective ranges.

| Order | Missing indegree | Constraint | Range |
|---|---:|---|---|
| 22 | 6 | uniform | $2<t\le33/10$ |
| 29 | 7 | uniform | $2<t\le37/10$ |
| 35 | 7 | regular | $2<t\le37/10$ |

In particular at standard weights the uniform minimum is between 17 and 22, and the regular minimum is at most 35. At $t=37/10$ the uniform minimum is between 24 and 29.

The exact interval $[1,1]$ is for **part (b)** of the project, existence at $(\varepsilon,\delta)=(1/4,1/2)$. Smaller unrestricted examples are known, including [PR #54](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/54) and [PR #138](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/138). The extra minima here concern the stated subclasses. We make no claim on the five-vertex Lean question.

This builds on the uniform spectral reduction, the auxiliary-polynomial method of [#2605, woud420-21](https://github.com/woud420/left-to-solve-biology/tree/9bd9de1ae18544e06cb62618f5a319aa7dbeb16f/evidence/ctln-target-free-clique-smallest-counterexample/woud420-21), the regular constructions of [#3282, woud420-27](https://github.com/woud420/left-to-solve-biology/tree/1076df576aa25fce000dda6e0f8dd8ce240b24fa/evidence/ctln-target-free-clique-smallest-counterexample/woud420-27) and [#3313, woud420-28](https://github.com/woud420/left-to-solve-biology/tree/90195496ea099dc51c30a4bf938aebfac90e4f42/evidence/ctln-target-free-clique-smallest-counterexample/woud420-28), and the coefficient enumeration of [#3341, woud420-29](https://github.com/woud420/left-to-solve-biology/tree/37ab14315d05d652a2a90e7310c6a95979751edc/evidence/ctln-target-free-clique-smallest-counterexample/woud420-29). The last gave the uniform lower bound 17 and a regular example of order 49 at standard weights. Here we work with individual irreducible factors, prove vertical-strip inequalities, and use the action of the automorphism group on rational invariant subspaces. The new finite examples use cyclic permutations of blocks.

## 1. Reduction and notation

Restrict to the support, which suffices for lower bounds and retains stability on the induced graph. A clique support would have equal activities by subtraction of the equations. Any outside target would then have input equal to $\varepsilon$ times that positive activity, impossible. Thus the support is a nonclique. Normalize drive to 1, since changing the positive drive just scales the solution.

Let $N_{ij}=1$ for $i\ne j$ with missing arc $j\to i$, zero otherwise. Then
$$
 I-W=\varepsilon(I+tN+sJ)
$$
with $J$ all ones. Uniform activity requires a common row sum $d>0$ of $N$. Conversely, given that row sum the full-support equations have the solution
$$
 x_i=(1+s)/(1+td+sn).
$$
Under stability the matrix is nonsingular, so in particular regularity forces uniform activity. The uniform line contributes a positive eigenvalue of $I-W$, and $J$ vanishes on the quotient by it.

The roots $z=x+\mathrm i y$ of the monic integer polynomial
$$
 C(X)=\det(XI+N)/(X+d)
$$
are the eigenvalues of $-N$ on that quotient. Strict stability is exactly $x<1/t$ for all these roots. Each has $|z|\le d$ by the row sums. Set $m=n-1$. From the zero diagonal and nonnegativity,
$$
 \sum_C x=d,\qquad m>td,\qquad
 \sum_C(y^2-x^2)=d^2-\operatorname{tr}N^2\le d^2. \tag{1}
$$
All root sums include multiplicities.

For a monic integer factor $P=X^h-aX^{h-1}+c_2X^{h-2}+\cdots$ call $a$ its trace and put
$$
 L(P)=\sum_P(y^2-x^2)=2c_2-a^2.
$$
For linear factors take $c_2=0$. These quantities add under multiplication. Trace is integral and $h>ta$.

## 2. Exact analytic and polynomial tools

### Bounds in vertical strips

For $j=4,5$ use the two columns of nonnegative integer weights $w_{jf}$ and the monic polynomials $f$ of `AUX` in `run.py`, listed by descending coefficients. Define
$$
 H_j(z)=y^2-x^2-10^{-6}\sum_{f:w_{jf}>0} w_{jf}\log|f(z)|.
$$
Take $+\infty$ at a pole. For every monic integer factor $P$ of $C$ after removing zero roots, if $t\ge3$,
$$
 L(P)\ge\sum_P H_j(z). \tag{2}
$$
Indeed, each $f$ is irreducible over $\mathbb Q$, checked modulo its listed prime by testing all possible monic divisors through half its degree. Except for $X$, each has at least one root with real part at least $1/3$, by the trace or by the exact Hurwitz test for the two quartics. Thus it cannot divide $P$. The absolute product of $f$ on the roots of $P$ is the absolute value of a nonzero integer resultant and is at least one.

The following are strict lower bounds on the entire indicated lines. All decimals in this proof are exact.

| $x$ | $H_4$ |
|---:|---:|
| $-3$ | $-14.74$ |
| $-7/3$ | $-10.21$ |
| $-2$ | $-8.19$ |
| $-1$ | $-2.93$ |
| $-2/3$ | $-1.40$ |
| $-1/3$ | $-0.18$ |
| $1/3$ | $1.402$ |

| $x$ | $H_5$ |
|---:|---:|
| $-4$ | $-21.80$ |
| $-7/2$ | $-17.48$ |
| $10/37$ | $1.36$ |

Between any two listed lines for a function we may interpolate the lower bounds linearly. Subtract the interpolating affine function of $x$. The difference is harmonic except at poles where it tends to $+\infty$, and tends uniformly to $+\infty$ as $|y|\to\infty$ in the strip. Apply the minimum principle to a sufficiently tall rectangle with small disks about the poles removed.

Here are details of the certificate for those lines. Put $u=y^2$. For $u\ge64$ and $|x|\le4$ each $|f(z)|\le64(2u)^{\deg f/2}$ from the absolute coefficient sums. The total scaled weight is at most 3 and the degree-weighted total at most 6. Hence
$$
 H_j\ge u-16-3\log64-3\log(2u)>2
$$
by monotonicity from 64. For $0\le u\le64$, `norm_poly` expands $|f(x+\mathrm i\sqrt u)|^2$ by the binomial theorem, clearing denominators. `vertical` uses interval Horner evaluation on closed intervals, with subdivision until the lower bound on $u$ and upper bounds on the logarithms of those squared moduli suffice. Each interval has nonnegative endpoints, so for a current range $[a,b]$ the minimum product uses $a$ and the maximum uses $b$. A failed subdivision at the finest grid would raise an error.

To bound logarithms, reduce by powers of two to $1\le v\le2$. Use $2\sum_{k\ge1,\ k\ {\rm odd}} r^k/k$ with $r=(v-1)/(v+1)\le1/3$. The omitted tail starting at 25 is at most $2/(25\cdot3^{25}(1-1/9))<10^{-12}$. Each of the first twelve terms is rounded down after multiplying by $10^{12}$. Adding 13 to the sum of floors thus gives a scaled upper bound. Use an upper or lower bound on $\log2$ according to the sign of its multiplier.

### The finite polynomial tests

The function `factors` enumerates **all** monic integer polynomials $P$ of degree $h$ with specified trace $a$, $c_2\le B$, and every root of real part $<1/\tau$. Trailing zeros are allowed. For $\tau=u/v$ in lowest terms, test the strictly Hurwitz polynomial $u^h P((X+v)/u)$ with descending coefficients
$$
 q_k=\sum_{j=0}^k\binom{h-j}{k-j}u^j v^{k-j} c_j,
 \qquad c_0=1,\quad c_1=-a. \tag{3}
$$
A Hurwitz polynomial with positive leading coefficient has all coefficients positive by real factorization. At step $k$ the only unknown in (3) is $c_k$, with multiplier $u^k$. For $k=2$ use $B$. For $k=3$ use $q_3<q_1q_2$ from the second Hurwitz determinant. For $k\ge4$, putting $r=k\bmod 2,\ i=\lfloor k/2\rfloor,\ b=\lfloor(h-r)/2\rfloor$, Newton's inequalities give
$$
 q_k\le\frac{(b-i+1)(i-1)q_{k-2}^2}{(b-i+2)i q_{k-4}}
$$
because the list $q_r,q_{r+2},\ldots,q_{r+2b}$ has only negative roots when used as polynomial coefficients. This gives a finite complete range of integers.

For completeness, the alternating-root argument from #3341 also justifies the prefix test. Write the transformed polynomial as $X^{h\bmod2}E(X^2)+X^{1-(h\bmod2)}O(X^2)$, where the exponents are the parity bit and its complement. The roots of $E,O$ are simple negative and strictly alternate in increasing order starting with $E$. Indeed on $X=\mathrm i y$ as $y$ increases from 0 to infinity the continuous argument increases from zero to the limit $h\pi/2$. A root $\zeta$ contributes the positive derivative $-\Re\zeta/|\mathrm i y-\zeta|^2$ and pairing conjugates gives the limit. Crossings of successive multiples of $\pi/2$ strictly below the limit account for all the roots, ordered by reversing $y$ to order $-y^2$. Conversely, these alternating negative roots and positive leading coefficients imply strict Hurwitz stability. Interpolate ordered roots and leading coefficients to the corresponding pair for $(X+1)^h$. No root can cross the imaginary axis during the deformation.

For a prefix ending at $k$, multiply by $X^\eta$ with $\eta=(h-k)\bmod2$. The new pair still strictly alternates, appending a zero root if $\eta=1$. Differentiate both members in their common variable $(h+\eta-k)/2$ times and divide by the factorial of this order. Differentiation preserves strict alternation starting with $E$. To see this, $O/E$ has simple poles with residues all positive if $\deg O=\deg E-1$ and all negative for equal degrees. Therefore $E'O-EO'$ has that strict sign. At consecutive roots of $E'$, $E$ alternates signs, forcing roots of $O'$ between them. For equal degrees the largest root of $E'$ has $E<0$ and hence $O'<0$, giving the extra root to its right. Rolle's theorem gives simplicity and strict negativity after one differentiation. The degree-one case has no roots after differentiation. Thus recombination in degree $k$ gives a Hurwitz polynomial with coefficients
$$
 \binom{\lfloor(h+\eta-j)/2\rfloor}{\lfloor(k-j)/2\rfloor}q_j,
 \quad 0\le j\le k.
$$
Only the prefix is used. At $k=h$ this is the original Hurwitz test.

The program obtains the following counts.

| $\tau$ | $h$ | $a$ | $B$ | Count |
|---:|---:|---:|---:|---:|
| 3 | 7 | 1 | 3 | 0 |
| 3 | 10 | 2 | 7 | 0 |
| 3 | 13 | 3 | 11 | 0 |
| 3 | 13 | 4 | 18 | 0 |
| 3 | 10 | 3 | 14 | 104 |
| $37/10$ | 12 | 1 | 4 | 1 |
| $37/10$ | 12 | 2 | 9 | 1 |
| $37/10$ | 12 | 3 | 15 | 2 |

Padding by powers of $X$ preserves the tests on trace, $c_2$ and real parts, so each row also controls smaller degrees. We use exact Routh first-column tests, multiplying each new row by the positive pivot and removing a positive common divisor when possible. Positive rescalings preserve all subsequent signs. A nonpositive pivot, including zero, fails strict stability.

## 3. Small orders for $t\ge3$

Suppose $n\le21$, so $m\le20$ and $1\le d\le6$. We first exclude $d\le4$. Apply (2) to all nonzero roots, of count $m'\le20$. The sum of their deficits $1/3-x$ is $m'/3-d$.

If $d\le3$ then $x\ge-d$. The table and interpolation give $H_4>4x$ for $x\ge-1$, $H_4>4x-0.2$ for $x\ge-2$, and $H_4>4x-2.75$ for $x\ge-3$, always with $x\le1/3$. For $d=3$ there are at most two roots with $x<-1$, at most one of them with $x<-2$, by the deficit sum. Thus $\sum H_4>12-2.75-0.2>9$. For $d=2$ at most three roots have $x<-1$, giving $\sum H_4>8-0.6>4$. For $d=1$ the first bound suffices. Each contradicts (1).

If $d=4$, then $13\le m'\le20$ and $x\ge-7/3$ by the other real parts. At most one root has $x<-1$. Interpolating on either side of $-1$ gives
$$
 H_4>3.25x+0.315-2.21\max(0,-1-x).
$$
The last maximum is at most $\max(0,m'-16)/3$ by the deficit sum. Hence $\sum H_4>13+0.315m'-2.21\max(0,m'-16)/3>16$, another contradiction.

### The possible factorizations

Factor $C$ over $\mathbb Q$ into monic integer irreducibles, counting multiplicities. Let $A$ be the sum of the positive traces, and $r$ the number of those factors. Then $A\ge d$ and $3A+r\le m\le20$. For $d=5$ or $6$, either there is a factor of trace at least 5 and degree at least 16, or exactly one of the following cases occurs.

* For $d=6$, two factors of degrees 7 and 13, with traces 2 and 4.
* For $d=6$, two factors of degree 10, each of trace 3.

To prove this, first suppose $A=6$. If $d=5$, a negative-trace factor takes at least one degree, forcing $r=1$. If $d=6$ we have $r\le2$. With two factors the degrees must be exactly $3a+1$ for their respective traces, giving the alternatives above or a factor of trace 5.

This leaves $A=d=5$ with $r\ge2$. Any remaining trace-zero factors together have degree at most 3 and contribute $L\ge0$ by (2) after removing zero roots, since each $x\ge-2/3$ and $H_4>4x$. For a positive trace $a$ the degree is at most $20-3(5-a)-1=3a+4$. The first three empty rows of the enumeration give
$$
 L\ge7,12,15\qquad\text{for }a=1,2,3,\ \text{respectively}.
$$
For $a=4$ the possible degrees are 13 to 16. Degree 13 gives $L\ge22$ by the fourth empty row. For degrees $14,15,16$ respectively each $x$ is at least $-1/3,-2/3,-1$, by the trace. Interpolation gives, respectively,
$$
 H_4>1.402-2.4(1/3-x),\qquad
 H_4>1.402-2.9(1/3-x),\qquad
 H_4>3.25x+0.315 .
$$
In each case summation gives $L>18$, so $L\ge20$ by parity. Every partition of 5 into two or more positive traces now costs at least 27 in total $L$, contradicting (1).

This proves the alternatives. In either two-factor alternative for $d=6$, $\operatorname{tr}N^2\le2$. Indeed the first costs at least $12+22$, and degree 10 at trace 3 costs at least 17 by the row of 104 possibilities, all with $c_2\ge13$, or by $c_2>14$. In the second alternative each factor costs at most $36-17=19$, so both occur in that same row. At least one has $c_2=13$ since $19+19>36$. The code checks that none with $c_2=13$ passes at $t=16/5$.

Consequently every order through 21 needs a factor of degree at least 10, and for $t\ge16/5$ one of degree at least 13. This gives the first two factor-bound lower results.

## 4. The symmetry obstruction

First consider a prime-order automorphism of the support. It commutes with $N$. Let its order be $p$ and its number of $p$-cycles be $k$. The nontrivial part, the image of the permutation minus identity over $\mathbb Q$, has dimension $k(p-1)$ and is invariant under $-N$. Its characteristic polynomial divides $C$ since the uniform line lies in the fixed subspace.

For odd $p$, let $b_s$ count the cycles in which the row adjacency of $N$ includes the displacement $s$ along the cycle, $1\le s<p$. The corresponding circulant diagonal block gives the same displacements at each vertex of that cycle. Write $\zeta=\exp(2\pi\mathrm i/p)$. On each of the $p-1$ nontrivial Fourier spaces, of dimension $k$, the trace of $-N$ is $-\sum_s b_s\zeta^{js}$, up to choice of Fourier sign. The total trace on the nontrivial part is $\sum_s b_s$. Moreover,
$$
 \frac{b_s+b_{p-s}}2<k/3. \tag{4}
$$
Indeed $k/3+\sum_s b_s\cos(2\pi js/p)$ is strictly positive for each $j$ by stability, including $j=0$ by inspection. Its average is $k/3$, while averaging against $\cos(2\pi js/p)$ gives the left side of (4), strictly less. For $p=2$ the nontrivial trace simply counts swapped pairs with both missing arcs, each contributing 2 to $\operatorname{tr}N^2$.

### A factor of degree at least 16 and trace at least 5

Let $P$ be that irreducible factor of degree $h$. It occurs just once. Its subspace $V=\ker P(-N)$ over $\mathbb Q$ has dimension $h$ and is a line over $\mathbb Q[X]/(P)$, with $X$ acting as $-N$. Indeed separability and multiplicity one give the dimension, and this field acts by polynomial evaluation. Every automorphism acts on $V$ by a scalar in the field, necessarily a root of unity.

Suppose one such scalar has order $q>1$. All $h$ eigenvalues of that action over $\mathbb C$ are primitive $q$-th roots, by the embeddings of the field. In a permutation each cycle with length divisible by $q$ contributes exactly $\varphi(q)$ such eigenvalues. Thus $\varphi(q)\lfloor21/q\rfloor\ge16$, which for $2\le q\le21$ leaves $5,7,17,19$. In these four cases at least $4,3,1,1$ cycles respectively must have length divisible by $q$. They must all have length exactly $q$. Raising the permutation to the least common multiple of its other cycle lengths preserves the nontrivial action and gives prime order $q$.

The nontrivial part now has dimension $16,18,16,18$, respectively, and contains $V$. As $h$ is a multiple of $q-1$ it fills that part. But (4) puts its trace at most $4,3,0,0$, respectively, by integrality of each $b_s+b_{q-s}$. This contradicts the trace at least 5.

Thus the group fixes $V$ pointwise, as well as the independent uniform line. The space fixed by the whole group has dimension equal to the number of orbits, giving at least 17 orbits.

### The two-factor alternatives

If the group is nontrivial, taking a power of a nonidentity element yields prime order $p$. The dimension $k(p-1)$ must be a sum of degrees of the two irreducible factors. With $kp\le21$, the only possibilities are $p=2$ with $k=7$ or 10, $p=11$ with $k=1$, and $p=3$ with $k=5$. At $p=2$ the nontrivial trace would be 2 or 3, impossible since $\operatorname{tr}N^2\le2$. At $p=11$ the trace would be 3, excluded by (4).

At $p=3$ the nontrivial degree-10 polynomial is the product of a polynomial over $\mathbb Z[\zeta]$ and its complex conjugate. Indeed the two Fourier matrices are conjugates with entries that are sums of integer multiples of powers of $\zeta$, using the same Fourier vector convention on each cycle. Every value at an integer is therefore $u^2-uv+v^2$ for integers $u,v$. A prime $p'\equiv2\bmod3$ dividing such a norm divides both $u$ and $v$, since otherwise there would be a nontrivial cube root of unity modulo $p'$ by considering $-u/v$ when $v\ne0$ modulo $p'$. So $p'^2$ also divides the norm. For **each** of the 104 polynomials the program finds a value at an integer from $-3$ to 3 divisible by a prime $p'\equiv2\bmod3$ through 83 exactly once. This rules out the final case.

Thus in the two-factor alternatives all vertices are fixed, and $n=21$. In every case there are at least 17 orbits. Since an orbit of size $b\ge2$ moves $b\le2(b-1)$ vertices, this proves the lower assertion of Theorem 1.

## 5. The larger ratio

Suppose $t\ge37/10$. For $n\le32$ we first show $d\ge6$. If $d=5$, each $x\ge5-30(10/37)>-7/2$. If $d\le3$, use $x\ge-d$. In both cases $H_5>5x$ by interpolation, giving $d^2>5d$ from (1) and (2), impossible. For $d=4$, $x\ge-4$, and at most one root has $x<-7/2$ since the sum of deficits is at most $31(10/37)-4$. Here $H_5>5x-2$ everywhere and $H_5>5x$ outside the exceptional range. Thus $d^2>5d-2$, again impossible. This proves the degree claim. Now $m>td\ge22.2$, proving the lower bound 24 in Theorem 3.

Impose the factor bound 12. Each positive trace $a$ is 1, 2 or 3 and each such factor has degree at least $4a$. The final three rows of the enumeration show $L\ge7a$. In the equality case the degree-12 polynomials after padding are exactly
$$
 X^8 F,\quad X^4 F^2,\quad F^3,\quad G
$$
for the corresponding traces, where $F=X^4-X^3+4X^2-2X+1$ and $G$ is `F12` in the code. Thus for an irreducible factor, equality requires $F$ or $G$.

Again let $A$ sum the positive traces. The other roots have total trace $d-A$ and count $b\le n-1-4A$. If $b>0$,
$$
 \sum_{\rm other}x^2 \le (A-d+(b-1)c)^2+(b-1)c^2,\qquad c=10/37.
$$
This follows by writing $x=c-v$ and using $\sum v^2\le(\sum v)^2$ for $v\ge0$. These roots contribute at least minus this bound to $L$.

* If $n\le32$ then $6\le d\le A\le7$. At $d=6$ we have $b\le7$ when $A=6$ and $b\le3$ when $A=7$. In either case the square bound is less than 4, so $L(C)>42-4>36$, impossible. Thus $d=7$ and $n\ge4A+1\ge29$.
* For $d=7$ and $n\le34$, either $A=8$ with $b\le1$, or $A=7$ with $b\le5$. The first gives $L(C)\ge56-1>49$. In the second case, after removing zeros, any remaining $b'$ roots among the other factors still have trace zero. Their real squares sum to at most $b'(b'-1)c^2<b'/2$ if $b'>0$. Their product has absolute value at least one by integrality. Thus their squared moduli sum to at least $b'$ by the arithmetic-geometric mean inequality, giving strictly positive $L$ for these roots, impossible since the positive-trace factors already cost at least 49. Only zeros remain and every positive-trace factor has equality.

For a regular graph $n\mid C(-d)$. Indeed $N-dI$ has zero row and column sums, so its adjugate vanishes if the rank is below $n-1$, and otherwise is an integer multiple of $J$. Its trace is the derivative of $\det(XI+N)$ at $-d$. The only possibilities above for $d=7$ are
$$
 C(X)=X^{n-29}F(X)^{7-3j}G(X)^j,\qquad j=0,1,2.
$$
The program checks the divisibility fails in all cases for $29\le n\le34$. This proves the asserted lower bounds with the factor restriction.

## 6. Construction and direct full-matrix checks

In each case the graph is the loopless complement of the following missing adjacency. The rows of `M22`, `M29` and `M35` specify a square table of masks of size $k$. Use vertices $ka+i$ with $0\le i<k$ and $a$ modulo $p$, plus vertex $kp$ when a root is specified. Bit $h$ of the entry in row $i$, column $j$ means row $ka+i$ reads the missing source $k((a+h)\bmod p)+j$ for every $a$. The root column is read by the indicated row types. The root row reads all vertices of the indicated types.

| Order | $p$ | $k$ | Read root | Read by root |
|---|---:|---:|---|---|
| 22 | 3 | 7 | 4 | 0, 5 |
| 29 | 7 | 4 | 1, 2, 3 | 0 |
| 35 | 7 | 5 | no root | no root |

The block shift $a\mapsto a+1$ fixing any root is an automorphism. The program checks this permutation, the missing degrees, the zero diagonal, simplicity, and absence of reciprocal missing pairs. It independently computes $\det(XI-N)$ from the traces of the full matrix powers. In increasing order the results are
$$
 (X-6)(X^7+2X^6+8X^5+10X^4+14X^3+9X^2+5X+1)^3,\quad
 (X-7)F(-X)^7,\quad (X-7)X^6 F(-X)^7 .
$$
These identities give the stated factor bounds. The search used the smaller matrices on Fourier spaces to find the masks. No search heuristic is needed to verify them.

Run `python3 -I run.py` with Python 3.12 and assertions enabled. Only the standard library is used. For every graph at $\varepsilon=1/4$ use $\delta=1/2$ and also $\delta=23/40$ for order 22 or $27/40$ for orders 29 and 35. At each of the six pairs the code checks legality and builds the **entire** scaled Jacobian $D(-I+W)$, where $D$ clears the weight denominators. It solves the drive-one equations on the uniform line and checks positivity and every row by exact substitution. There are no off-support inequalities and the missing arcs certify a nonclique. By Newton identities on the full scaled matrix it computes the characteristic polynomial, then tests all leading Hurwitz determinants by fraction-free elimination with checked exact divisions. Positive scaling preserves stability, which also gives uniqueness of the linear solution. The upper endpoint test and the quotient reduction prove the whole existence range. All inequalities used for certification are checked with unbounded integers or exact rational arithmetic.
