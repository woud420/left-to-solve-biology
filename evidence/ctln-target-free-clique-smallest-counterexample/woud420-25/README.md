# Stable CTLN noncliques with leading coefficient at most one on the $bt$ scale

Put $t=1+\delta/\varepsilon$, $s=1/\varepsilon-1$ and $b=t/s$, so $t>2$ and $0<b<t(t-2)$ describe the legal weights. Write $n_{\min}(t,b)$ for the minimum order of a stable counterexample to the target-free clique conjecture.

**Theorem 1.** Along every sequence of legal real weights with $t\to\infty$ and $b/\log t\to\infty$,
$$
 \limsup\frac{n_{\min}(t,b)}{bt}\le 1.
$$
More precisely, for every $\xi>0$ the construction below gives full-support counterexamples of order at most $(1+\xi)bt$ eventually along every such sequence.

**Theorem 2.** Along every sequence with $t\to\infty$, $b\ge1$, $b(\log t)^2/t\to0$, and $b$ rational with reduced numerator bounded by $t^C$ for some fixed $C$,
$$
 \liminf\frac{n_{\min}(t,b)}{bt}\ge \frac{57}{64}.
$$
The lower bound applies to active support size. In particular if $b=\lceil t^\alpha\rceil$ for any fixed $0<\alpha<1$,
$$
 \frac{57}{64}
 \le\liminf\frac{n_{\min}(t,b)}{bt}
 \le\limsup\frac{n_{\min}(t,b)}{bt}\le 1 .
$$
We do not claim the exact limiting constant or a logarithmic lower bound at fixed $b$.

The interval $[1,1]$ certifies part (b), existence at $(\varepsilon,\delta)=(1/4,1/2)$. Smaller standard examples are known, including [PR #54](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/54) and [PR #138](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/138). This work concerns dependence on the weights. It makes no claim of a new standard minimum or a resolution of the five-vertex question.

## Predecessors and new steps

The upper bound of [#3018, woud420-24](https://github.com/woud420/left-to-solve-biology/tree/d16f5a0307f44717d91e17111ac99948cf9afc40/evidence/ctln-target-free-clique-smallest-counterexample/woud420-24) gives coefficient 256 on the scale of Theorem 1, using four paths and a binary tree. Here we use the optimized integer boundaries of [#2616, woud420-22](https://github.com/woud420/left-to-solve-biology/tree/7596f7f3f1ac7b80132ece49919d61ddc734c0eb/evidence/ctln-target-free-clique-smallest-counterexample/woud420-22). Eliminating alternate sites reduces the two-step cost per long path to about $t$. Additional signed coordinates and a fixed set of auxiliary paths realize the boundary changes by binary entries. Letting the number of main paths grow in the choice of the construction brings the coefficient down to 1.

The earlier lower coefficient on this scale in [#2914, woud420-23](https://github.com/woud420/left-to-solve-biology/tree/a2cc0d7f705afdf2a32ec8bed4a7326415a197e0/evidence/ctln-target-free-clique-smallest-counterexample/woud420-23) is $1/2$. We combine its spectral-degree argument with the auxiliary inequality from [#2605, woud420-21](https://github.com/woud420/left-to-solve-biology/tree/9bd9de1ae18544e06cb62618f5a319aa7dbeb16f/evidence/ctln-target-free-clique-smallest-counterexample/woud420-21). In this regime the trace $n/b$ can greatly exceed the non-Perron negative mass. We isolate the excess of the Perron root over that trace, accounting for every factor that contributes to the excess. The program repeats the exact auxiliary certificate. Both proofs are given here.

## Proof of Theorem 1

As usual $N_{ij}=1$ for a missing arc $j\to i$ between distinct vertices and zero otherwise, with the CTLN graph containing exactly the other arcs between distinct vertices. Put $J=\mathbf1\mathbf1^T$ and
$$
 K=(I-W)/\varepsilon=I+tN+sJ .
$$
We will show $Kx=(1+s)\mathbf1$ has $x>0$ and that all eigenvalues of $K$ have positive real parts. This gives a strictly stable Jacobian $-\varepsilon K$ at drive 1, full support and no off-support conditions.

### A signed boundary and elimination of alternate coordinates

Fix $0<\delta_0<\min(1/4,\xi/5)$. We first recall the integer boundary lemma from woud420-22. There is a fixed list of integers $c_1=-1,c_2,\ldots,c_a$ such that the length-$l$ tridiagonal matrix with entries $1$ above and $-1$ below the diagonal, zero elsewhere, and $c_i$ **added** in positions $(1,i)$, has every eigenvalue in
$$
 \Re x>-(1+\delta_0/2)/l
 \tag{3}
$$
for all sufficiently large $l$.

For completeness, write $Q(w)=w^a+c_1w^{a-1}+\cdots+c_a$. If $Q$ avoids zero on the unit circle and the exterior half-plane region $|w|\ge1,\ \Re w\ge0$, then the limiting upper bound on $l$ times the largest real-part loss is
$$
 L(Q)=\max_{|\theta|\le\pi/2}\cos\theta\,
 \log\frac{|Q(-e^{-\mathrm i\theta})|}{|Q(e^{\mathrm i\theta})|}.
$$
Indeed if $-y$ is an eigenvalue with $\Re y>0$, write $y=w-w^{-1}$, $w=\exp(u+\mathrm i\theta)$, $u>0$, $\cos\theta>0$. The unmodified determinants $F_i$ after adding $yI$ are
$$
 F_i=\frac{w^{i+1}-(-1/w)^{i+1}}{w+1/w}
$$
by the tridiagonal recurrence. First-row expansion gives $F_l+\sum_{i=1}^a c_iF_{l-i}=0$, so $w^{l+1-a}Q(w)=(-1/w)^{l+1-a}Q(-1/w)$. The ratio of polynomial values is bounded, hence $u=O(1/l)$. Its log modulus differs from the boundary value by $o(1)$ uniformly. Since $\Re y=2\cos\theta\sinh u$, this proves the asserted upper bound.

For a rational polynomial $P=(w^2-w/k+\tau)^k$ with rational $0<\tau<1$, all roots are inside the circle for large integer $k$. On the circle put $v=w/(w^2+\tau)$. By reality of coefficients,
$$
 \log\frac{|P(-1/w)|}{|P(w)|}=k\log\left|\frac{1+v/k}{1-v/k}\right|
 \longrightarrow 2\Re v
$$
uniformly. At $w=e^{\mathrm i\theta}$, $2\cos\theta\,\Re v\le 2/(1+\tau)$ by direct multiplication. Choose $\tau$ near 1 and then $k$ large so $L(P)<1+\delta_0/4$.

Write $P=w^r-w^{r-1}+p_2w^{r-2}+p_3w^{r-3}+\cdots$. Choose an integer $b_0$ with $p_2+b_0+p_3>0$. For large positive multiples $m_0$ of a common denominator of $P$, take
$$
 Q(w)=w^{r+2}-w^{r+1}+m_0P(w)-b_0w^{r-1}.
$$
This is integral with second coefficient $-1$, and $Q/m_0\to P$ uniformly on the circle. Thus $L(Q)\to L(P)$ and by Rouché exactly $r$ roots are inside the circle with none on it. The remaining roots are strictly on the left. Indeed for $z=\pm\mathrm i\sqrt{m_0}$ substitute $w=zu$, $\zeta=1/z$ and divide by $w^r z^2$. Near $u=1$ the equation is
$$
 u^2-1+\zeta(1/u-u)-p_2\zeta^2/u^2-\zeta^3(b_0/u+p_3/u^3)+O(\zeta^4)=0.
$$
The derivative at $(u,\zeta)=(1,0)$ is 2 and the analytic root has expansion
$$
 w=z+p_2/(2z)+(p_2+b_0+p_3)/(2z^2)+O(|z|^{-3}),
$$
with negative real part for large $m_0$. This proves (3) after fixing one such boundary.

Now use paths of length $2l$ before elimination, with $l=\lceil(1+\delta_0)t/2\rceil$. Keep the odd coordinates $u_i$ and eliminate the even coordinates $v_i$ using $x v_i=u_{i+1}-u_i$, $u_{l+1}=0$. The resulting determinant is $\det(x^2I-x A-C)$ on $l$ coordinates, where the row formulas are
$$
\begin{aligned}
 (Au)_1&=\sum_{2j-1\le a} c_{2j-1}u_j, &
 (Cu)_1&=u_2-u_1+\sum_{2j\le a} c_{2j}(u_{j+1}-u_j),\\
 (Au)_i&=0, &
 (Cu)_i&=u_{i-1}-2u_i+u_{i+1}\qquad(i\ge2).
\end{aligned}
 \tag{4}
$$
The elimination is valid at $x\ne0$ and the determinant identity extends polynomially. By (3) the roots have real part above $-1/t$ eventually.

### Auxiliary paths and constants

Take $r_0=\max(1,\sum_{j\ge2,\ 2j-1\le a}|c_{2j-1}|)$ auxiliary paths of length $l_0=\lceil2t\rceil$ each. Their two matrices have $A=-\operatorname{diag}(1,0,\ldots,0)$ and $C$ tridiagonal with off-diagonals 2, first diagonal $-2$ and later diagonals $-4$. They also give real parts above $-1/t$ eventually. Here is the elementary bound from woud420-23. At a root $-y$ with $\Re y>0$ write $y=\sqrt2(w-w^{-1})$, $w=\exp(u+\mathrm i\theta)$, $u>0$, $\cos\theta>0$. For the constant diagonal $y^2+4$ the determinants are
$$
 F_j=2^j\frac{w^{2j+2}-w^{-2j-2}}{w^2-w^{-2}}
$$
by the recurrence. Then $F_{l_0}-(2+y)F_{l_0-1}=0$ gives $w^{4l_0}(w-1/\sqrt2)=-(w^{-1}+1/\sqrt2)$. Hence $4l_0u\le\log(3+2\sqrt2)<2$ and $\Re y\le 2\sqrt2\sinh u<2/l_0$ eventually.

Choose an integer $r>r_0$ sufficiently large, depending only on $\delta_0$ and the fixed boundary. There are $r-r_0$ main paths as in (4), and $r$ paths in total. Set
$$
 m=(r-r_0)l+r_0 l_0,\quad B=\lceil(1+2\delta_0)r\rceil,\quad
 \lambda=1+4\delta_0,\quad M=\lceil Bt\rceil,\quad S=\lceil\lambda bt\rceil .
 \tag{5}
$$
All constants other than $t,b$ and quantities defined from them are fixed while taking $t\to\infty$.

### Binary realization

We specify the rows of $N$, calling their nonzero columns parents. There is a class $L$ of size $M$ with reference 0, the $m$ path sites, finitely many signed copies described below and extra vertices to fill the class. All path coordinates are understood as differences relative to 0. A signed copy of an interior site $j\ge2$ of a main path will represent either $u_j$ or $-u_j$ on an invariant subspace.

The basic classes besides $L$ are a singleton $A_*$, a class $T$ of auxiliary vertices, one singleton hub $B_i$ for each block type, a class $H_i$ of intermediate vertices for that type, and $S$ sinks. Block types are pairs $(d_i,a_i)$ of positive integers. Each vertex of $H_i$ has a specified $d_i$-subset of $L$ and the hub $B_i$ as parents. Each row of $L$ uses exactly $k_i$ vertices of $H_i$ as parents, specified below. All occurrences of one type are combined in a single class. The class $T$ has $\max_i a_i$ vertices. The remaining parent rules are

* $A_*$ receives all of $L$ and each vertex of $T$ receives only $A_*$.
* $B_i$ receives all of $L$ and the first $a_i$ vertices of $T$.
* Every sink receives only the hub for type $(1,1)$.

Each row of $L$ uses $r$ parents within $L$, normally the first sites of all paths. In a row at a first site replace that site itself by 0. At a main first site also make the following changes. For every term $c_{2j-1}u_j$ with $j\ge2$ in (4), replace $|c_{2j-1}|$ distinct auxiliary starts by that many distinct new signed copies of $j$, with sign equal to the coefficient's sign. Use disjoint starts for all these replacements in one row, possible by the choice of $r_0$. The signed copies themselves keep the normal within-$L$ parents.

In differences relative to 0, the within-$L$ action on the main starts realizes the first line of (4) for $A$, with extra negative terms involving only auxiliary starts. The auxiliary paths have their required $A$ unchanged. Thus this coupling is block triangular. To implement $C$ we next specify the two-step counts through the intermediate classes. All types except one have $a_i=d_i$.

**Two copies of a tree.** Take a universe consisting of all path sites and 0 and pad it with extra vertices from $L$ to a multiple of $z_0=2^{\lfloor\log_2 t\rfloor}$. Divide it into consecutive blocks of size $z_0$ and use a binary tree on each. Include a vertex of $H_i$ for each block of each dyadic size $d_i=1,2,\ldots,z_0$ running over powers of 2. Given an excluded leaf, a row of $L$ uses its sibling blocks on the way to the top of its own tree, and all other whole trees. If a universe has only one whole tree, omit its unused whole-tree vertex in each copy. These blocks partition the universe minus precisely that leaf. The number of chosen blocks of each size is independent of the exclusion.

Take two disjoint copies of these intermediate vertices. Normally both exclude 0. For a path site $i$ use $i$ as the exclusion in both copies, contributing $-2u_i$ relative to the reference row. Do the same for a positive signed copy using its original site. For a negative signed copy of $j$ exclude $j-1$ in one tree and $j+1$ in the other. These sites exist on all sufficiently long paths since only fixed boundary positions need copies. Its two-step contribution so far is $-u_{j-1}-u_{j+1}$.

**Two further trees.** Repeat the two-copy procedure on a universe of the auxiliary sites and 0 with its own padding. Exclude the target site for an auxiliary target and 0 otherwise. This supplies an additional $-2u_i$ at each auxiliary site. Thus auxiliary starts need two positive units restored. The extra padding for both universes and the finitely many signed copies fit inside $L$, since $M\sim Bt$, $m/t\to (r-r_0)(1+\delta_0)/2+2r_0$, and each padding uses fewer than $t$ vertices.

**Single-site blocks.** All corrections below use extra vertices of type $(1,1)$. A layer consists of separate vertices for its allowed single-site blocks, with each row of $L$ using exactly one vertex from the layer.

* The first row of $C$ in (4) may need additional negative entries after the $-2u_1$ already supplied. For each unit $-u_j$ needed in that correction, use a separate layer choosing $j$ by default and 0 in just the target row. This contributes the requested negative unit by subtraction of the reference row.
* All remaining adjustments are positive units. They include the immediate neighbors in (4), the positive parts of the first-row correction, auxiliary neighbors with coefficient 2, the restoration at auxiliary starts and $+2u_j$ for each negative signed copy. Use as many layers as the largest number needed in one row. Each allows any path site and 0, with 0 the default. Thus each positive unit can be requested separately. Positive signed copies use the same neighbors as their original sites.

Finally add one vertex of type $(1,1+B)$, with single-site block 0 and used in every row of $L$. This produces no difference term. No other entries are used. The parent sets in each row are disjoint, with no loops. There are missing arcs and the support is not a clique.

### The quotient and size estimates

The subspace constant on each class is invariant for $N$ and $J$ by the fixed counts per block type. On the quotient $J$ vanishes. Differences in $T$ and among sinks have zero output. The remaining coordinates are differences in $L$ and in each $H_i$, taken relative to one reference in each class. Write the induced action as
$$
 \begin{pmatrix}\widetilde A&U\\ V&0\end{pmatrix}.
$$
Because all original blocks have constant row sums, $UV$ on differences is obtained by subtracting the reference row in the two-step counts through the $H_i$. Thus $\widetilde A$ and $UV$ are exactly the two difference actions just specified.

Both have image in the subspace where extra coordinates are zero and each signed copy equals the indicated signed path coordinate. Indeed signed copies have zero within-$L$ difference output, as do their original nonstart sites. Their two-step rows are the corresponding signed copies of the originals, and all extra rows replicate the reference. On this image subspace the actions are block triangular with the main and auxiliary diagonal blocks $A,C$. For nonzero $x$, elimination of the intermediate differences gives the determinant of
$$
 x^2 I-x\widetilde A-UV
$$
times a power of $x$. The image condition gives only powers of $x$ beyond the stated main and auxiliary factors. This proves strict stability on the quotient after forming $K$ by (3) and the auxiliary estimate.

For use on the classes put
$$
 k=\sum_i k_i,\quad d=\sum_i k_i d_i,\quad d'=\sum_i k_i a_i=d+B .
$$
There are $O(\log t)$ types and $k=O(\log t)$. Indeed the number of whole trees in each universe is bounded in terms of the fixed constants. There are $O(t)$ intermediate vertices, with $\sum_i |H_i|(d_i+a_i)=O(t\log t)$ by summing the dyadic levels. Also $\sum_i a_i=O(t)$ and $|T|=O(t)$. The two pairs of trees and the fixed number of single-site layers give
$$
 2m+2r_0l_0\le d\le 2m+2r_0l_0+4t+O(1).
 \tag{6}
$$
Hence the total size is $n=S+O(t)$ and $n/(bt)\to\lambda<1+\xi$. We still need positivity and stability on the classes.

### The class equations

Denote the matrix of $N$ on the classes by $Q_0$ and the column of class sizes by $z$. The all-ones matrix acts there by $\mathbf1 z^T$. Consider $(I+XQ_0)^{-1}\mathbf1$, writing $l_*,a,u,\beta_i,v_i,w$ for its entries at $L,A_*,T,B_i,H_i$ and the sinks. The parent rules imply
$$
 a=1-MXl_*,\quad u=1-Xa,\quad \beta_i=a-a_iXu,\quad
 v_i=(1+a_i X^2)u-d_i X l_*,\quad w=(1+X^2)u .
$$
The $L$ equation becomes
$$
 (1+rX-dX^2)l_*+(kX+d'X^3)u=1 .
$$
Since $u=1-X+M X^2 l_*$ and the substitutions outside $L$ are triangular with diagonal 1,
$$
 \mathcal D=\det(I+XQ_0)=1+rX-dX^2+kMX^3+Md'X^5 .
$$
Consequently
$$
\begin{aligned}
 P&=\mathcal D l_*=1-kX+kX^2-d'X^3+d'X^4,\\
 F&=\mathcal D u=1+(r-1)X+(M-r-d)X^2+dX^3,\\
 G&=\mathcal D a=1+(r-M)X+(Mk-d)X^2+Md'X^4 .
\end{aligned}
 \tag{7}
$$

At $X=t$, $\mathcal D,P,F$ are positive for large $t$ and
$$
 t F(t)-P(t)=-1+(1+k)t+(r-1-k)t^2+(M-r+B)t^3-Bt^4>0
$$
by $M\ge Bt$, $B>r$ and $k=O(\log t)$. Hence $v_i=u+(a_i-d_i)t^2u+d_i t(tu-l_*)>0$. Also $G(t)\sim Md't^4$, $F(t)\sim dt^3$ and $\max_i a_i\le\max(t,1+B)$, so $\max_i a_i t F(t)/G(t)\le 1/B+o(1)$. All hub entries are positive. This proves positivity of $y=(I+tQ_0)^{-1}\mathbf1$. The full-support equilibrium has class activities $(1+s)y/(1+s z^Ty)$.

### Stability on the classes

Write $h$ for the number of types and set $R=\sum |H_i|$, $W=\sum |H_i|d_i$, $Z=\sum |H_i|a_i$. Summing (7) with multiplicities gives
$$
 E=\mathcal D z^T (I+XQ_0)^{-1}\mathbf1
 = [|T|+R+S-X\sum_i a_i+(S+Z)X^2]F
 +(M-WX)P+(h+1)G .
$$
The rank-one determinant formula gives
$$
 f(X)=b\det(I+X(Q_0+\mathbf1 z^T/b))=b\mathcal D+XE.
 \tag{8}
$$
It suffices that the degree-six reversal $w^6 f(1/w)$ be Hurwitz. Then all nonzero eigenvalues of $Q_0+\mathbf1 z^T/b$ have positive real parts, and multiplying by $t$ and adding the identity gives the required stability on this subspace.

By (6), on any sequence with $b/\log t\to\infty$ we can pass to a subsequence with $d/t\to D$, where
$$
 0<D\le r(1+\delta_0)+8r_0+4 .
$$
Since $r_0$ is fixed, for $r$ large we have $B-D\ge\delta_0 r/2$ uniformly. Also $U_0=r-1-B/\lambda$ grows linearly in $r$ by (5). Thus $r$ can be fixed sufficiently large that $U_0>0$ and
$$
 V_0=B-D-D/U_0>0
$$
for every possible limit $D$.

Let $p_i=[X^i]f(X)/S$ in order from $i=0$ to 6, giving the descending coefficients of the reversal after positive rescaling. From (7) and (8),
$$
\begin{aligned}
 t p_0&\to1/\lambda,\qquad p_1\to1,\qquad p_2\to r-1-D/\lambda,\\
 p_3/t&\to B-D,\qquad p_4/t\to D,\\
 p_5/t&\to B-D+BD/\lambda,\qquad p_6/t\to D .
\end{aligned}
$$
Indeed $S\sim\lambda bt$, $k,h=O(\log t)$ and $W,Z=O(t\log t)$. In $p_2$ the terms from $E$ other than $(r-1)S$ are $O(t\log t)=o(S)$. In $p_3/t,\ldots,p_6/t$ the terms from $E$ other than $S(1+X^2)F$ have numerators $O(t^2\log t+t\log^2t)=o(St)$. In this last range only $bMd'/(St)$ survives from $b\mathcal D$.

The first two Routh rows are $(p_0,p_2,p_4,p_6)$ and $(p_1,p_3,p_5,0)$. At each step subtract from the earlier of the two rows the later row multiplied by the ratio of their first entries, then delete the first coordinate and append zero. The third row has first entry tending to $U_0$ and second and third entries asymptotic to $Dt$. Dividing subsequent rows by $t$ to read their limits and omitting trailing zeros gives in order
$$
 (V_0,V_0+BD/\lambda),\quad (D,D),\quad(BD/\lambda),\quad(D).
$$
All first entries are positive eventually, including $p_0=b/S>0$. This proves the Routh test on every convergent subsequence of $d/t$, so a sequence of failures is impossible. Theorem 1 follows.

## Proof of Theorem 2

A clique support has equal activities by subtraction of the fixed point equations, and an outside target receiving all arcs would have positive net input $\varepsilon$ times the common activity. Thus restricting a counterexample to its active support gives a full-support nonclique. Use $n$ for the active size. Put
$$
 H=N+J/b,\quad z=n/b,\quad W_j=\mathbf1^TN^j\mathbf1,\quad e=W_1.
$$
The equilibrium gives $(I+tN)v=\mathbf1$ with $v>0$, dividing by a positive common right side. A zero row of $N$ implies $v_i=1$, hence a zero column. Every nonisolated vertex has a predecessor and there is a cycle. Extending walks backwards gives $W_{j+1}\ge W_j\ge1$ for $j\ge1$.

Write $\rho=\lambda_1,\ldots,\lambda_p$ for the nonzero eigenvalues of $H$ counted with multiplicities, beginning with its Perron root. We have $\rho>\operatorname{spr}(N)\ge1$ and $x_i=\Re\lambda_i>-1/t$. Let $y_i=\Im\lambda_i$. Summing the Perron equation solved with $(\rho I-N)^{-1}$ and using the trace gives
$$
 0<e/(b\rho)\le\gamma=\rho-z
 =\frac1b\sum_{j\ge1} W_j/\rho^j < (p-1)/t,\qquad
 \sum_{i>1}|x_i|\le 2p/t .
 \tag{9}
$$
By rank $2\le p\le e+1$. When $z\ge\rho/2$ we have $e\le2n\gamma$, and otherwise $\gamma>1/2$. Hence $n>t/2$.

### The nonzero degree

We detail the bound $p=\Omega(t/\sqrt n)$ of woud420-23. Suppose $p\sqrt n/t\to0$ on a sequence. Then $\gamma=o(1)$, $z\ge\rho/2$ eventually, and $e\le2n\gamma=o(\sqrt n)$. The second trace gives
$$
 \operatorname{tr}N^2+\sum_{i>1}|\lambda_i|^2
 \le \rho^2-z^2-2e/b+8p^2/t^2 .
$$
When $\rho\le2\sqrt e$ we have $\rho^2-z^2\le4\sqrt e\,\gamma=o(1)$. Otherwise $W_j\le e^2(\sqrt e)^{j-2}$ for $j\ge2$ by the Euclidean norms of the degree vectors and $\|N\|_F=\sqrt e$. Thus (9) gives
$$
 \rho^2-z^2-2e/b\le 2\rho\gamma-2e/b\le4e^2/(b\rho)=o(1).
$$
So there are no digons eventually and $\sum_{i>1}|\lambda_i|^2=o(1)$.

The third trace now gives
$$
 \operatorname{tr}N^3=\rho^3-z^3-3ze/b-3W_2/b+o(1).
$$
When $\rho\le2\sqrt e$ use $\rho^3-z^3\le12e\gamma=o(1)$. Otherwise expanding $z=\rho-\gamma$ and using $\gamma e/b\le\rho\gamma^2$ gives
$$
 \rho^3-z^3-3ze/b-3W_2/b
 \le\gamma^3+\frac3b\sum_{j\ge3} W_j/\rho^{j-2} .
$$
For $k\ge1$, walks of length $2k+1$ are specified by their odd-numbered edges, so $W_{2k+1}\le e^{k+1}$. Walks of length $2k+2$ are specified by $k$ alternating edges covering their first $2k$ vertices and the last two consecutive edges, so $W_{2k+2}\le e^k W_2$. Since $e/\rho^2<1/4$, the sum with its prefactor is $O(e^2/n+e\gamma)=o(1)$ by (9). Hence there are no directed triangles either.

Let $F=\det(I+XH)$ and $D=\det(I+XN)$. Now $D_2=D_3=0$ and $D_4\le0$ in coefficient notation by the expansion in principal minors. Indeed only four-cycles contribute at degree four. Using
$$
 bF=D\left(b+X\sum_{j\ge0}(-X)^j W_j\right)
$$
as a formal series gives $bF_1=n$, $bF_2=-e$, $bF_3=W_2$ and $bF_4\le-W_3$. Thus $p\ge4$. By stability the coefficient at degree four of $b(1+X/t)^pF(X/(1+X/t))$ is positive, pairing conjugate factors after the shift. But it is at most
$$
 -W_3+(p/t)W_2+n(p/t)^3+b(p/t)^4<0
$$
eventually by $W_3\ge W_2\ge1$, $p\sqrt n/t\to0$, $b<t^2$ and $n>t/2$. The contradiction proves the bound.

### A trace inequality and its exact certificate

For the list of monic integral polynomials and weights $(w,f)$ in `AUX` write $c_f=w/10^6$. The auxiliary inequality from woud420-21 is
$$
 Y-\sum_f c_f\log |f(Y)|\ge 57/32\qquad(Y\ge0)
 \tag{10}
$$
with the left side infinite at any zero. Here is the replay. The function tends to infinity at infinity and at zero, since $f(Y)=Y$ occurs. Each finite minimum must be a zero of
$$
 10^6\prod_f f-\sum_f w f'\!\prod_{g\ne f}g .
$$
The program forms this degree-183 polynomial over the integers and verifies a strict sign change on 183 disjoint positive intervals $[u,u+3]/10^{10}$ from `CRITICAL`, accounting for every root.

On each interval lower bound $Y$ by the left endpoint and upper bound $|f(Y)|$ by interval Horner evaluation. For a logarithm argument $a/b$ in $[1,2]$ put $r=(a-b)/(a+b)$. Use the first 12 terms $2r^j/j$ for positive odd $j$, rounding each down after scaling by $10^{12}$. The omitted tail before scaling is at most $2(1/3)^{25}/(25(1-1/9))<10^{-12}$. Thus adding 13 to the sum of floors gives an upper bound. Reduce other positive arguments by powers of 2, using the upper bound on $\log 2$ for positive exponents and the lower bound for negative ones. This gives minimum lower bound
$$
 \frac{356251801137386221}{200000000000000000}>57/32.
$$
Consequently, uniformly in real $y$ and $|x|\le t^{-1/4}$,
$$
 y^2-\sum_f c_f\log|f(-(x+\mathrm i y)^2)|\ge 57/32-o(1).
 \tag{11}
$$
Indeed the left side tends uniformly to infinity at large $|y|$ with $|x|\le1$ by polynomial growth. For bounded $y$ take subsequential limits at $x=0$, using (10) or divergence at a zero.

### Isolating the factors contributing to the Perron excess

Assume $n\le bt$ since larger sizes already suffice. Write $b=u/v$ in lowest terms. Then $p/\log t\to\infty$ by the nonzero degree bound and $b(\log t)^2/t\to0$. Rank-one expansion gives the integer polynomial $u\det(XI-H)$, hence $\prod_{i>1}|\lambda_i|\ge1/(u\rho)$. The factor $u\rho$ grows at most polynomially by hypothesis and $\rho\le z+p/t$. The arithmetic-geometric mean and the second trace yield
$$
 (1-o(1))p\le\sum_{i>1}|\lambda_i|^2
 \le2z\gamma+\gamma^2+8p^2/t^2=2z\gamma+o(p),
 \tag{12}
$$
since $p\le n\le bt=o(t^2)$. In particular $\gamma=\Omega(p/t)$ by $z\le t$.

Remove zero roots and factor the integer polynomial into primitive irreducibles with positive leading coefficients and an integer content. Count each factor with multiplicity. Let $q$ count roots in factors of degree at least $L=\sqrt{p/\log t}$. We claim
$$
 \gamma\le q/t+o(p/t).
 \tag{13}
$$
In fact $\gamma=-\sum_{i>1}x_i$. Large factors contribute at most $q/t$, excluding the Perron root in this sum. The product of all leading coefficients is at most $u$, so there are at most $\log_2 u=O(\log t)$ nonmonic factors. All small nonmonic factors and the possible small factor containing the Perron root contribute at most $O(L\log t/t)=o(p/t)$ to this upper bound. In every remaining small monic factor the sum of real parts is an integer greater than $-L/t>-1$ eventually, hence nonnegative. This proves (13), so $q=\Omega(p)$.

For each auxiliary $f$ and each large factor $P$ with leading coefficient $a$, the resultant of $P$ and $f(-X^2)$ is a nonzero integer for all large $t$ since $L\to\infty$. Thus
$$
 \sum_{P(\lambda)=0}\log|f(-\lambda^2)|\ge-2\deg(f)\log a .
$$
Summing over large factors costs at most $2\deg(f)\log u=o(p)$. Discard the Perron root if present and the other roots with $|x_i|>t^{-1/4}$. By (9) we discard $O(1+p t^{-3/4})$ roots, each discarded logarithm bounded above by $O(\log t)$ because $|\lambda_i|\le\rho=O(t)$. The total cost is still $o(p)$. Apply (11) and sum over the retained roots. By (12) and (13),
$$
 (57/32)q-o(p)\le\sum_{i>1}y_i^2\le2z\gamma+o(p)
 \le 2zq/t+o(p).
$$
Using $q=\Omega(p)$ and $z=n/b$ proves Theorem 2.

## Direct replay of two finite examples

Run `python3 -I run.py` in Python 3.12 with assertions enabled. It uses only the standard library and exact integer and fraction arithmetic. The finite examples specialize the construction below the asymptotic threshold and are verified directly. Each takes three main paths with $c=(-1,2,-1,1)$ and one auxiliary path. For (4) the main first row acts by $-u_1-u_2$ and $-3u_1+2u_2+u_3$ respectively. A signed copy of site 2 supplies $-u_2$. The only further within-$L$ term is the negative coupling from the auxiliary start.

| $t$ | $b$ | $l=l_0$ | $B$ | $S$ | Total size | $(\varepsilon,\delta)$ |
|---|---|---|---|---|---|---|
| 3 | 1 | 6 | 128 | 20000 | 20726 | $(1/4,1/2)$ |
| 12 | 4 | 16 | 128 | 150000 | 152298 | $(1/4,11/4)$ |

The checker constructs all parent lists, tests that every row is loopless with distinct parents and a missing arc, and verifies every class action and two-step difference row. It solves the full-support equilibrium on the classes and verifies the equations by substitution, with minimum activity $4726/741536341$ in the standard graph. There are no off-support inequalities.

Newton's identities from traces compute characteristic polynomials on the classes. The program checks $\mathcal D$ and (8) on the actual matrices and tests the reversal of (8) and the characteristic polynomial for the negative of the class restriction of $bK$. It computes the main signed path factor before eliminating the even variables and verifies the eliminated formula by direct determinants at $2l+1$ distinct integers. For the auxiliary path it uses the recurrence with variable $(1+Y)/t$ and checks it at $2l_0+1$ arguments by direct determinants (the off-diagonal signs are flipped by alternating diagonal signs, which preserves the determinant). The remaining factors of $\det(YI+K)$ outside the class and path factors are $Y+1$, with total multiplicity $n-g-2m$ where $g$ is the number of classes. All nontrivial factors pass exact Routh-Hurwitz tests by positivity of every leading Hurwitz determinant, using fraction-free elimination. The asymptotic proof is separate from this finite replay.
