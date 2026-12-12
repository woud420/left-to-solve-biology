# Lower bounds at all real CTLN weights and an 80-vertex regular graph

Write $t=1+\delta/\varepsilon$, $s=1/\varepsilon-1$ and $b=t/s$, so the legal range is $t>2$, $0<b<t(t-2)$. Logarithms are natural unless a base is given.

**Theorem 1.** There are absolute constants $c,C>0$ such that for all sufficiently large $t$ and *every* legal real $b$, the support size $n$ in any stable counterexample to the target-free clique conjecture satisfies
$$
 n\ge c t\min\{\sqrt t,b^{12/25}\}.
 \tag{1}
$$
For $2\le b\le t^{1/4}$ there is also the estimate
$$
 n\ge c t\sqrt b\,
 \exp\left(-C\frac{(\log b)^2}{\log t\,\log(\log t/\log b)}\right).
 \tag{2}
$$
Three consequences describe the endpoint ranges.

* $n=\Omega(t^{3/2})$ for $b\ge t^{25/24}$.
* $n=\Omega_A(t\sqrt b)$ for $1\le b\le\exp(A\sqrt{\log t\,\log\log t})$ for any fixed $A>0$.
* $n\ge t b^{1/2-o(1)}$ whenever $b\to\infty$ with $\log b=o(\log t)$.

There is no restriction on rationality, degrees, or activity classes. For orientation, [#3172, woud420-26](https://github.com/woud420/left-to-solve-biology/tree/a609cf5638d3a4830566e9e33890ea7fb41ff882/evidence/ctln-target-free-clique-smallest-counterexample/woud420-26) gave $n>t\min(b,t)^{9/20}$ when $b\ge t^{\sigma_0}$ for fixed $\sigma_0>0$. The estimates above improve the exponent and include arbitrarily slowly growing $b$. For bounded $b$, [#2605, woud420-21](https://github.com/woud420/left-to-solve-biology/tree/9bd9de1ae18544e06cb62618f5a319aa7dbeb16f/evidence/ctln-target-free-clique-smallest-counterexample/woud420-21) gives a stronger lower bound $c' t\sqrt{\log\log t}$. Stronger results also hold in several rational ranges, see [#3057, woud420-25](https://github.com/woud420/left-to-solve-biology/tree/9259bbd81859c52b6a080268d9d2572793795246/evidence/ctln-target-free-clique-smallest-counterexample/woud420-25). The gap with the constructions remains open.

**Theorem 2.** A single loopless digraph on 80 vertices with indegree and outdegree both 69 gives a uniform, strictly stable full-support nonclique equilibrium at every legal $s$ for $2<t\le18/5$. The interval $[1,1]$ certifies part (b), existence at the standard $(\varepsilon,\delta)=(1/4,1/2)$. Smaller standard examples are already known, including [PR #54](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/54) and [PR #138](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/138). There is no claim here about the minimum at standard parameters or the five-vertex Lean question.

## Roadmap for the lower bounds

We build on the arithmetic cancellation and reversed derivatives of #3172. Several changes matter.

1. The same quantity $n(\rho-n/b)$ controls the missing-arc determinant and the degree needed after each derivative, even when the Perron root $\rho$ is very close to $n/b$.
2. When $b$ is polynomially large we track the cost of differentiation as a function of the *current* degree. Summing those costs gives a square rather than a linear loss in the logarithmic estimate. We also allow a coefficient comparison ratio tending to zero arbitrarily slowly, which gives the first endpoint above.
3. When $b$ is subpolynomial we locate a root of each new polynomial to additive precision $O(1/t)$. This gives sharper control of all the other roots. We use concentration at an absolute index scale that can be a vanishing fraction of the degree, compare successive coefficients at different radii, and estimate the number of steps at each cost.

### Initial facts

Suppose first that (1) fails, so along some sequence $t\to\infty$ the ratio of the left side to the right side without $c$ tends to zero. To handle (2) by the same proof, its failure would give a sequence in its range with
$$
 \frac{n}{t\sqrt b}\exp\!\left(i\frac{(\log b)^2}{\log t\,\log(\log t/\log b)}\right)\longrightarrow0
 \tag{3}
$$
where $i$ here is the sequence index. This follows by taking $C=i,\ c=1/i$ and choosing $t\ge i$ large. Both failures give $n=o(t^{3/2})$.

Restrict to the support. A clique support would have equal activities by subtraction of its equations, and an outside target would then have positive input equal to $\varepsilon$ times that common activity. Hence the support is a full-support nonclique on its induced graph. Put $N_{ij}=1$ if $i\ne j$ and $j\to i$ is missing, and zero otherwise. Let $J=\mathbf1\mathbf1^T$ and
$$
 H=N+J/b,\quad z=n/b,\quad e=\mathbf1^TN\mathbf1,\quad W_j=\mathbf1^TN^j\mathbf1 .
$$
We have $(I-W)/\varepsilon=I+tH$, so the eigenvalues of $H$ have real parts above $-1/t$. The positive equilibrium gives $(I+tN)v=\mathbf1$ with $v>0$ by dividing by the positive common right side. A zero row forces $v_i=1$ and hence a zero column as well since $t>1$. Thus every nonisolated vertex has a predecessor in the missing graph. It contains a cycle, and extending walks backwards gives $W_{j+1}\ge W_j\ge1$ for $j\ge1$.

List the nonzero eigenvalues of $H$ as $\rho=\lambda_1,\ldots,\lambda_p$, with multiplicity. By Perron comparison $\rho>\operatorname{spr}(N)\ge1$. Solving the Perron equation with $(\rho I-N)^{-1}$ and summing, and using the trace, gives
$$
 \frac{e}{b\rho}\le\gamma=\rho-z
 =\frac1b\sum_{j\ge1} W_j/\rho^j<\frac{p-1}{t},\qquad
 \sum_{i>1}|\Re\lambda_i|\le 2p/t.
 \tag{4}
$$
By rank, $2\le p\le e+1$. Define
$$
 A=n\gamma .
$$
For $z\ge\rho/2$, we have $e\le2A$. Otherwise $\gamma>1/2$ gives $n<2A$. Thus $A\ge p/4$ and $n>t/2$ in both cases, using (4). In either proposed failure we have $b\to\infty$ and we pass to a subsequence where $\log_t b$ converges. For (3) the limit must be zero by $n>t/2$.

Define the polynomials
$$
 D(X)=\det(I+XN),\quad E(X)=X\mathbf1^T\operatorname{adj}(I+XN)\mathbf1,\quad
 F(X)=\det(I+XH)=D(X)+E(X)/b.
$$
Here $D,E$ are integral. We use subscripts for coefficients. In formal series
$$
 bF=D\left(b+X\sum_{j\ge0}(-X)^j W_j\right).
 \tag{5}
$$

## The degree reductions

Write $L=\log t$. At step $i$ (now indexing the reductions) we have degree $d\ge1$ and
$$
 G_j=C_j P_j,\quad P_j=\tau D_j+E_j/b\quad(0\le j\le d).
 \tag{6}
$$
Initially $G=F,\ d=p,\ \tau=1$. Each earlier step $s<i$ started with degree $d_s$, took a derivative of order $k_s\le0.23d_s$ and left degree $d_{s+1}\le d_s/3$. Put
$$
 C_j=\prod_{s<i}\frac{\binom{d_s-k_s}j}{\binom{d_s}j},
 \quad m=C_1,\quad \eta=-\log_t m,\quad r=t^{-1}(1+L^{-2})^i .
$$
The empty product is one. We have
$$
 d\le m^4p,\qquad
 0\le\log(m^j/C_j)\lesssim j^2/d,\qquad (c_0m)^j\le C_j\le m^j
 \tag{7}
$$
for an absolute $c_0>0$. Indeed $0.77^4>1/3$. In the ratio of binomials each term $(d_s-k_s-h)/(d_s-h)$ for $0\le h<j$ differs from $1-k_s/d_s$ in logarithm by $O(h/d_s)$ since $h\le d_s/3$. Sum over $h$ and use $\sum_{s<i}1/d_s=O(1/d)$.

We maintain three conditions, all valid initially.
$$
 \begin{split}
 \eta&\le0.03,\\
 \sum_{j=0}^d|P_j-F_j|+\sum_{j>d}|F_j|&\le i\,t^{-t^{0.01}},\\
 \Re\mu_j&\ge-r \quad (1\le j\le d),
 \end{split}
 \tag{8}
$$
where $\mu_j$ are the roots of $w^dG(-1/w)$. A stronger bound on $\eta$ will be maintained separately in each regime. We always have $i=O(L)$, so $r\le2/t$ eventually, and $\tau=G_0$ differs from 1 by less than any inverse power of $t$. All estimates are uniform over the steps satisfying the stated conditions. Equivalently one can choose any such step on each member of the sequence and apply the estimates to these choices.

### Moment estimates and a lower bound on degree

Degree one is impossible in (8) since $F_2=-\operatorname{tr}(N^2)/2-e/b\le-t^{-2}$. The roots sum to $Z=mz/\tau$, and $G_2<0$ gives $\sum\mu_j^2=Z^2-2G_2/G_0>Z^2$. With $x_j=\Re\mu_j,\ y_j=\Im\mu_j$,
$$
 \sum y_j^2\le (Z+dr)^2+dr^2-Z^2=O((Z+dr)dr).
$$
After omitting a root of largest real part,
$$
 \sum_{\rm others}|x_j|=O(dr),\qquad
 \sum_{\rm others}|\mu_j|^2=O((Z+dr)dr).
 \tag{9}
$$
For $Z\le 2dr$ this holds without omission. Otherwise $x_{\max}(Z+dr)+dr^2\ge Z^2$ forces $x_{\max}\ge Z-O(dr)$.

In the product $G(X)=G_0\prod(1+\mu_j X)$, a conjugate pair costs linear coefficient at most $2|x_j|$ and quadratic coefficient $|\mu_j|^2$ in absolute value. If the omitted root is nonreal, its conjugate is among the other roots, so (9) bounds both at the cost of an absolute factor. Thus coefficientwise absolute values are bounded by the coefficients of
$$
 C(1+C(Z+dr)X)\exp(C dr X+C(Z+dr)dr X^2)
 \tag{10}
$$
with an absolute constant $C$.

We claim
$$
 d\gtrsim m t\gamma,\qquad A/d\lesssim n/(m t).
 \tag{11}
$$
This holds immediately if $dr\ge m\rho$. Otherwise, (10) for any fixed $K$ gives
$$
 \sum_{j\ge2}|G_j|(K/(m\rho))^j=O_K(dr/(m\rho)).
$$
Use $K=1/c_0$ and (7). Evaluating $F(-1/\rho)=0$ by (8) gives $1-z/\rho=O(dr/(m\rho))$, proving (11). The error is negligible since $1<\rho\le z+n/t$ is polynomially bounded.

We also need the uniform bound
$$
 d\ge t^{0.02}.
 \tag{12}
$$
Suppose $d<t^{0.02}$ and set $a_*=d/(mt)\le t^{-0.95}$. Then $\gamma=O(a_*)$ by (11), so $z\ge\rho/2$ and $e\le2A=O(n a_*)=O(t^{0.55})$.

We first rule out directed cycles of lengths two and three. If $z\le t^{0.4}$ then (7) and (10) give $|P_j|\lesssim(z+a_*)^{j-1}a_*=o(1)$ for $j=2,3$ when present. Hence $F_2,F_3=o(1)$ by (8). The formula for $F_2$ rules out digons. Now $F_3=\operatorname{tr}(N^3)/3+W_2/b$ by (5), ruling out directed triangles.

For $z>t^{0.4}$ we give the trace calculation. By (4),
$$
 \operatorname{tr}N^2+\sum_{i>1}|\lambda_i|^2
 \le \rho^2-z^2-2e/b+8p^2/t^2 .
$$
Here $\sqrt e/\rho=o(1)$ and $W_j\le e^2(\sqrt e)^{j-2}$ for $j\ge2$ by the degree vector norms and $\|N\|_F=\sqrt e$. Therefore $\rho^2-z^2-2e/b\le 2\rho\gamma-2e/b\lesssim e^2/n=o(1)$ by (4). Since $p\le e+1$ this rules out digons and makes the cubic contributions from the other eigenvalues $o(1)$. Then
$$
 \operatorname{tr}N^3=\rho^3-z^3-3ze/b-3W_2/b+o(1)
 \le\gamma^3+\frac3b\sum_{j\ge3}W_j/\rho^{j-2}+o(1),
$$
using $z=\rho-\gamma$ and $e/b\le\rho\gamma$. For $k\ge1$, walks of length $2k+1$ are determined by their odd-numbered edges, so $W_{2k+1}\le e^{k+1}$. For length $2k+2$ take the alternating edges covering the first $2k$ vertices and the final two consecutive edges to get $W_{2k+2}\le e^k W_2$. Summing geometrically gives a bound $O(e^2/n+e^3/(n\rho))=o(1)$ for the sum with its prefactor, using $e\lesssim n a_*$. This rules out triangles too.

Thus $D_2=D_3=0$ and $D_4\le0$, since only four-cycles can contribute at degree four. By (5), $F_4\le-W_3/b$, so $d\ge4$ by (8). The shifted polynomial
$$
 S(X)=(1+rX)^d G(X/(1+rX))=G_0\prod_{j=1}^d(1+(\mu_j+r)X)
 \tag{13}
$$
has nonnegative coefficients by pairing conjugates. But $P_2<0,\ P_3=W_2/b,\ P_4\le-W_3/b$. Applying (7) to $S_4\ge0$ gives
$$
 W_3\lesssim a_* W_2+n a_*^3+b a_*^4,
$$
impossible since $W_3\ge W_2\ge1$. This proves (12).

### A common reduction rule

Put $u=\tfrac12\log_t\max(1,A/d)$. We have
$$
 u\le0.27,\qquad |D_j|\le(C A/j)^{j/2}\ \ (j\ge1),\qquad
 |D_j|\le t^{u j}\exp(O(d))\ \ (0\le j\le d).
 \tag{14}
$$
Indeed (11) bounds $A/d$ by $O(t^{0.53})$. For $z\ge\rho/2$ we have $\|N\|_F^2=e\le2A$. Otherwise use a positive Perron vector $w$ of $H$ and the similar matrix with entries $N_{ij}\sqrt{w_j/w_i}$. Each row has squared norm at most $\rho$, so the total is at most $n\rho\le2A$. Since the diagonal vanishes, Hadamard's row bound gives $|D(X)|\le\exp(A|X|^2)$. Use Cauchy's bound at $\sqrt{j/A}$ and $t^{-u}$ respectively.

Suppose we have proved
$$
 \max_{0\le j\le d}|G_j|t^j\le t^{\xi d},\qquad 0\le\xi=o(1).
 \tag{15}
$$
Then $|P_j|\le t^{-(1-\eta)j+\xi d+O(d/L)}$ by (7). Since $P_d\ne0$, we have $D_d\ne0$, or $bP_d=E_d$ would be a nonzero integer tending to zero. Put
$$
 \theta=d^{-1}\log_t |D_d|,\quad
 \omega=P_d/D_d,\quad U_j=P_j-\omega D_j,\quad
 \ell=\max\{j\le d:U_j\ne0\}.
$$
We have $1\le\ell<d$ since $D_1=0,\ P_1=z$. For all $h,j\le d$,
$$
 b(D_hP_j-D_jP_h)=D_h E_j-D_j E_h\in\mathbb Z .
 \tag{16}
$$
At $h=d,\ j=\ell$ this is nonzero. Its term $b D_\ell P_d$ is $o(1)$ by (14) and (15). Consequently
$$
 0\le\theta\le u+O(1/L),\qquad
 (1-\eta)\ell/d\le\theta+\xi+O(1/L).
 \tag{17}
$$
Here and below $O(\log t)$ ordinary logarithmic costs can be absorbed in $O(d)$ by (12). In particular $\ell\le d/3$.

Choose $q\ge0$ and $k=\lceil qd\rceil\le0.23d$ so that
$$
 (1+u-\eta)q-(u-\theta)>2\xi+C_1\log L/L
 \tag{18}
$$
for a sufficiently large absolute $C_1$. Replace $d$ by $\ell$, $\tau$ by $\tau-\omega$, and on $0\le j\le\ell$ put
$$
 G_j^{\rm new}=C_j\frac{\binom{d-k}j}{\binom dj}U_j.
$$
This gives (6) with the updated weights. By (14) and (15) the sum of $|\omega D_j|$ for $0\le j\le d$ is below $t^{-0.6d}$ eventually. Since $U_j=0$ above $\ell$, (12) ensures the error condition of (8) persists.

For the root condition, differentiate $w^dG(-1/w)$ exactly $k$ times and divide by $d!/(d-k)!$, obtaining
$$
 f_k(w)=\sum_{j\le d-k}\frac{\binom{d-k}j}{\binom dj}G_j(-1)^j w^{d-k-j}.
$$
Its roots $\zeta$ have real parts at least $-r$ by Gauss–Lucas. By Jensen's formula applied to $t^{d-k}f_k(w/t)$ on the unit circle,
$$
 \prod_\zeta \max(1,t|\zeta|)\le 2(d+1)t^{\xi d}
$$
using (15) and $G_0\ge1/2$. In the half-plane $\Re w\le-r(1+L^{-2})$ we have $|w-\zeta|\ge1/(t L^2)$ and $|w|\le |w-\zeta|(1+t L^2 |\zeta|)$. Multiplication gives
$$
 |f_k(w)|\ge |w|^{d-k}\,t^{-\xi d-O(d\log L/L)}.
$$
Replacing $P_j$ by $U_j$ changes each coefficient before the binomial ratio by an amount satisfying
$$
 t^j C_j |\omega D_j|\le
 t^{-(1-\eta+\theta)d+(1+u-\eta)j+\xi d+O(d/L)}.
$$
For $j\le d-k$ the exponent is at most
$(u-\theta-(1+u-\eta)q+\xi+O(1/L))d$. By (18) and $|w|\ge1/t$ the total change is smaller than the lower bound for $|f_k(w)|$. Thus $w^{d-k}G^{\rm new}(-1/w)$ has no zero there, proving the new root condition of (8). It remains to justify (15), choose $q$, and keep $\eta$ small.

### Concentration at a varying radius

For $S$ in (13), normalize $S_j y^j$ by $S(y)$ at $y\ge0$ and call the mean index $h(y)$. It is continuous with $h(0)=0$. The index is distributed as a sum of independent variables taking values in $\{0,1,2\}$ by the linear and paired quadratic factors, so its variance is at most $4d$.

We use the following estimate. Let $Y=t^{1-\delta}$ for fixed $0<\delta<1$ and let $H_*=d\,t^{-o(1)}\le d$. For each $0\le y\le Y$ there exists $j$ with
$$
 |j-h(y)|\le 3H_*/L^2,\qquad
 S(y)e^{-o(H_*)}\le |G_j|y^j\le S(y)e^{o(H_*)}.
 \tag{19}
$$
The upper bound holds for every $j$ by inverting the substitution in (13) with $-r$, since $(1+ry)^d=\exp(o(H_*))$. By Chebyshev's inequality and (12) some $k$ within $H_*/L^2$ of the mean satisfies $S_k y^k\ge S(y)/(2(d+1))$. Use
$$
 S_k y^k=\sum_{j\le k}\binom{d-j}{k-j}(ry)^{k-j}G_j y^j.
$$
For $l=k-j\ge H_*/L^2$ the binomial weight times $(ry)^l$ is at most $(\mathrm e d r y/l)^l\le t^{-\delta l/2}$. The factor $(1+ry)^d$ from the inverse costs $\exp(O(d t^{-\delta}))$, negligible against this tail. Thus the remaining terms supply at least half the lower bound in modulus. Their absolute weights sum to at most $(1+ry)^d$, proving (19).

Each factor of $S/G_0$ has value at most a fixed power of $t$ on $[0,Y]$ by (9) and the bound on real parts. Its logarithm there is at most $O(L)$ times its expected degree. For a value $v\ge2$ the expectation is at least $1/2$, and for $v<2$ use $\log v\le 2(v-1)/v$. Hence
$$
 \log S(Y)\le O(1+h(Y)L).
 \tag{20}
$$

## Polynomially growing $b$

First suppose $\lim\log_t b>0$. Only the proposed failure of (1) applies. Set
$$
 B_*=\max\{1,n/t,\min(\sqrt t,b^{12/25})/L\},\qquad
 a=\log_t B_* \longrightarrow\alpha\in(0,1/2].
$$
Then $B_*=o(\min(\sqrt t,b^{12/25}))$. Maintain the stronger bound $\eta\le0.04a$. This holds initially and gives $u\le0.52a+O(1/L)$ by (11).

### The coefficient bound

Set $R=m/\sqrt{r(Z+dr)}$. By (9), on $|X|=R/m$ the product of all but the omitted factor in $G$ has modulus at most
$$
 \exp\left((R/m)\sqrt{d\sum_{\rm others}|\mu_j|^2}\right)=\exp(O(d)).
$$
The omitted factor costs at most a polynomial factor in $t$, so Cauchy's inequality and (7) give $|P_j|\le\exp(O(d))R^{-j}$. Moreover,
$$
 \frac{t^{2u}}{R^2}\lesssim
 \frac{B_*^2}{m^2 b} + \frac{B_* d}{m^3 t^2}
 \le \frac{B_*^{2.08}}b+\frac{B_*^2}t=o(1),
 \tag{21}
$$
using $d\le m^4p$ and $2.08<25/12$. Also $R\ge t^{\alpha/3}$ eventually since $R^{-2}\lesssim B_*^{1.04}/b+B_*/t$.

For every fixed $0<\delta<1$ take $Y=t^{1-\delta}$. We show $h(Y)=o(d)$. Otherwise let $h(Y)\ge c_*d$ on a subsequence for some $c_*>0$. Take an equally spaced grid on $[\alpha c_*/10,c_*]$ of mesh at most $L^{-2}$. For each grid value $s_*$ choose $y\le Y$ with $h(y)=s_*d$ and an index $j$ from (19) with $H_*=d$. Thus
$$
 j=s_*d+O(d/L^2),\qquad
 |P_j|\ge t^{-j}e^{-o(d)}/2
$$
since $C_j\le1$ and $S(y)\ge1/2$. Each $D_j$ is nonzero, since otherwise the nonzero integer $bP_j$ tends to zero by the upper bound just proved.

For indices $k,j$ at consecutive grid values,
$$
 b|D_k P_j|\le \exp(O(d)) (t^u/R)^j=o(1)
$$
by (14), (21) and $|k-j|=O(d/L^2)$. The same holds after interchanging $k,j$. Thus (16) forces all selected ratios $P_j/D_j$ to be equal. Taking $k$ at $c_*$ and $j$ at $\alpha c_*/10$ gives
$$
 t^{-j}e^{-o(d)}/2\le|P_j|\le |D_j||P_k|
 \le \exp(O(d))t^{u j-\alpha k/3},
$$
a contradiction because $u\le0.27$. This proves $h(Y)=o(d)$. By (20) and the inverse substitution, $\max_j|G_j|Y^j\le t^{o(d)}$. As this works for every fixed $\delta>0$, taking a limsup of the logarithm divided by $dL$ proves (15).

### Summing the losses

Set $\delta_*=10^{-6}\alpha$ and
$$
 q=\max\!\left(0,\frac{u-\theta}{1+u-\eta}\right)+\delta_*.
$$
This satisfies (18), and $k/d\le0.23$ eventually since $u\le0.261$ and $\eta\le0.02$. The useful per-step estimate is
$$
 -\log(1-k/d)\le(0.29 u+5\delta_*)\log(d/\ell).
 \tag{22}
$$
For $0<\theta\le u\le0.261$ one has
$$
 \log\frac{1+u-\eta}{1+\theta-\eta}
 \le\frac{u-\theta}{0.98}
 \le 0.29u\log(0.98/\theta).
$$
Indeed, with $x=\theta/u$ and $c_*=0.29\cdot0.98$, it suffices that
$c_*\log(0.98/(0.261x))-1+x>0$. Its minimum occurs at $x=c_*$, where the logarithm exceeds $\log13>2.55$ and $2.55 c_*>1-c_*$. The program checks the rational inequalities, bounding $\log13$ below by a partial sum of $2\operatorname{arctanh}(6/7)$. For $\theta>u$ the positive part of the logarithmic ratio is zero. Adding $\delta_*$ and rounding costs at most $2\delta_*$ in the left side of (22) eventually. By (17), $\log(d/\ell)\ge\log(0.98/\theta)-o(1)$ if $\theta$ stays bounded below by a positive constant, and always $\log(d/\ell)\ge\log3$. This proves (22) in that case. If $\theta\to0$, then $\ell/d\to0$ and (22) holds as well. These alternatives suffice by subsequences.

For a current step $i$ sum (22) over past steps $s<i$. Put $u_s=\tfrac12\log_t\max(1,A/d_s)$. Whenever $u_s>0$,
$$
 u_s\log_t(d_s/d_{s+1})=2u_s(u_{s+1}-u_s)\le u_{s+1}^2-u_s^2,
$$
and the inequality between the outer expressions holds at zero too. Hence
$$
 \eta\le 0.29u_i^2+5\delta_*\log_t(p/d)
 \le 0.29(0.52a+O(1/L))^2+7.5\delta_*.
$$
This leaves a positive constant of slack below $0.04a$ since $0.29\cdot0.52^2/2+8\cdot10^{-6}<0.04$ and $a\to\alpha>0$. One more derivative costs only $O(1/L)$ in $\eta$, so the stronger bound persists. The reduction can therefore always be repeated at smaller positive degree, a contradiction.

## Subpolynomial $b$

It remains to handle $\log b=o(L)$, including (3). Put
$$
 B=\max(1,n/t),\quad M=1+\log B+\log L,\quad H_0=M/L,\quad
 R_0=\log(1/H_0),\quad D_*=1+\frac{M^2}{L R_0}.
$$
Here $B=t^{o(1)}$ in both proposed failures. Then $M=o(L)$, $H_0=o(1)$, $R_0\to\infty$, $D_*=o(M)$, and for every fixed $K>0$ we have
$$
 (B/\sqrt b)\exp(K D_*)\to0.
 \tag{23}
$$
In fact for the proposed failure of (1), $B=o(b^{12/25})$ gives this since $D_*=o(\log b)$ when $\log b\ge\log L$, and $D_*=O(1)$ otherwise. For (3), $B\le\sqrt b$ eventually and $B\le 2n/t$, so
$$
 D_*=O\!\left(1+\frac{(\log b)^2}{L\log(L/\log b)}\right)
$$
by the same split at $\log L$. This proves (23).

Maintain
$$
 -\log m\le K D_*
 \tag{24}
$$
for a sufficiently large absolute $K$. In particular $\eta=o(1)$ and $u=O(H_0)$ by (11). We use absolute constants in the estimates below. The threshold for them to apply may depend on fixed $K$ since $K D_*=o(M)$. Put
$$
 \Lambda=A/\sqrt b,\qquad
 \Lambda/d\lesssim B/(m\sqrt b)=o(1),\qquad
 \Lambda\ge p/(4\sqrt b)\ge t^{0.019}
 \tag{25}
$$
by (11), (12), (23) and (24). Also $\Lambda=d\,t^{-o(1)}$ since $p\ge d$.

### Locating a large root

Here $z,\rho,Z=t^{1+o(1)}$, $dr\le t^{o(1)}$ and $m\gamma t\gtrsim mp/B\ge t^{0.019}$. By (9) there is a unique largest-real-part root $\mu_*$, necessarily real, since $x_{\max}\ge Z-O(dr)$ and the other real parts have absolute sum $O(dr)$. We claim
$$
 \mu_*=m\rho+O(r),\qquad
 \sum_{\rm others}|\mu_j|^2\lesssim m^2 z\gamma .
 \tag{26}
$$

Indeed (7) gives $0\le1-C_j/m^j\lesssim j^2/d$, with no error for $j=0,1$. The product estimate (10) at $2/(c_0 m\rho)$ gives
$$
 \sum_{j=2}^d j^2 |P_j|\rho^{-j}
 \le O\!\left(\sum_{j=2}^d |G_j|(2/(c_0m\rho))^j\right)
 =O(dr/(m\rho)).
$$
Thus $|G(-1/(m\rho))-F(-1/\rho)|=O(r/(m\rho))$ by (8). In the product for $G(-1/(m\rho))$ all factors besides the one at $\mu_*$ have product $1+O(dr/(m\rho))$, by pairing conjugates and using (9). Since $F(-1/\rho)=0$, this proves the first estimate. For the second use $\sum\mu_j^2\ge Z^2$ and (9) to obtain
$$
 \sum_{\rm others}|\mu_j|^2\le \mu_*^2-Z^2+O((dr)^2)
 \le O(m^2 z\gamma).
$$
Here $r=o(m\gamma)$, $\gamma\le p/t\le B$, and $m^2 z\gamma\ge t^{0.019-o(1)}$, whereas $(dr)^2\le t^{o(1)}$.

### Concentration on the scale $\Lambda$

For $\Lambda\le j\le d$ we now have
$$
 |P_j|\le (C A/(b j))^{j/2}.
 \tag{27}
$$
Use the circle of radius $y=m^{-1}\sqrt{b j/A}=t^{o(1)}$ by (25) and $A\ge p/4$. By (26) and the paired factors,
$$
 \max_{|X|=y}|G(X)|
 \le O(1+m\rho y)\exp(O(dr y+m^2 z\gamma y^2))\le \exp(O(j)).
$$
Use $z\gamma=A/b$, then Cauchy's bound and (7). This proves (27).

Put $Y=t^{3/4}$. For a sufficiently large absolute $C_2$,
$$
 h(Y)\le C_2\Lambda.
 \tag{28}
$$
Otherwise take a grid on $[C_2\Lambda/8,C_2\Lambda]$ of mesh at most $\Lambda/L^2$. At each grid value choose $y\le Y$ with that mean index and an index $j$ as in (19), using $H_*=\Lambda$. For each selected index $P_j$ is nonzero by (19), and each $D_j$ is nonzero by (27) and integrality of $E_j$ when $D_j=0$. Indeed $A/(b j)=O(1/\sqrt b)$ and $j\ge\Lambda$.

For successive selected indices $k,j$ we have by (14) and (27)
$$
 b|D_k P_j|\le\exp(o(\Lambda))(C\Lambda/j)^j=o(1)
$$
for large enough $C_2$, and likewise with $k,j$ exchanged. The error uses $|j-k|=O(\Lambda/L^2)$ and the fact that the log of the bound in (14) varies by $O(L)$ per index here. Thus (16) again gives equal ratios $P_j/D_j$ along the grid.

Take $j$ at the lower end, $k$ at the upper end, and now use the radius $y$ for $j$ alone. By (19) and (27),
$$
 e^{-o(\Lambda)}/2\le |G_j|y^j\le (my)^j(C A/(b j))^{j/2},
$$
so $my\gtrsim b^{1/4}$. By the upper bound of (19) for $k$ at the same $y$, and (7),
$$
 \frac1{|D_j|}\le\left|\frac{P_k}{P_j}\right|
 \le \exp(O(k))(my)^{j-k}.
$$
But $|D_j|\le(C\sqrt b)^{j/2}$ by (14) and $k/j\to8$. This is impossible as $b\to\infty$, proving (28).

### Reduction cost and number of steps

By (20), (28) and the inverse substitution we have $|G_j|Y^j\le t^{O(\Lambda)}$ since $drY=o(\Lambda)$. Thus
$$
 |P_j|\le t^{-0.73 j+O(\Lambda)}
$$
eventually by (7) and $\eta=o(1)$. This already suffices to define $\theta,\omega,\ell$ as in the reduction rule. Indeed $D_d\ne0$ and $bD_\ell P_d=o(1)$ because $\Lambda=o(d)$ and $u=o(1)$. Using (16) at $d,\ell$ gives
$$
 \ell/d=O(H_0+\Lambda/d).
 \tag{29}
$$
Here $\theta\le u+O(1/L)$ by (14).

We strengthen to (15) with
$$
 \xi=O(H_0+\Lambda/d).
 \tag{30}
$$
For $j\le\ell$ we have $|G_j|t^j\le t^{O(\ell+\Lambda)}$. For $\ell<j\le2d/3$, use $G_j=C_j\omega D_j$, $|\omega|\le|P_d|\le t^{-(0.73-o(1))d}$ and (14) to get $|G_j|t^j\le1$. By the forward substitution (13), the coefficients $S_j t^j$ through degree $2d/3$ are at most $\exp(O(d))t^{O(\ell+\Lambda)}$ since $rt\le2$.

For any higher degree $j$, take a largest single monomial contribution to $S_j t^j$ in the positive product $S(tX)/G_0$, so its weight is at least $S_j t^j/(3^d G_0)$. Partition its choices between two new monomials, taking the constant 1 in the other monomial at each factor and assigning the chosen degree to the monomial of smaller current degree. Their degrees differ by at most 2, both are below $2d/3$ eventually, and the product of weights is unchanged. Thus the same form of upper bound holds at every degree. The inverse substitution gives $\max |G_j|t^j\le\exp(O(d))t^{O(\ell+\Lambda)}$, proving (30) by (29).

Take $q=C_3(H_0+\Lambda/d)$ with a sufficiently large absolute $C_3$. Then (18) holds since $\eta=o(1)$, $u=O(H_0)$, $\theta\ge0$ and $\log L/L\le H_0$. Also $q=o(1)$, so $k/d\le0.23$ eventually. Each step costs $O(H_0+\Lambda/d)$ in $-\log m$.

To check (24) sum over the earlier steps $s<i$. We have
$$
 \log(p/d)\le \log(C B/m)\le 2M
$$
eventually by (11), $A\ge p/4$ and (24). In the steps where $\Lambda/d_s\le H_0$, the degree shrinks by a factor $d_{s+1}/d_s\le O(H_0)\le\sqrt{H_0}$ by (29). There are at most $4M/R_0$ such steps. For every other step, $d_s<\Lambda/H_0$, while $d>\Lambda$ by (25). Since degrees decrease by factors of at least three, these number at most $R_0/\log 3$. Also $\sum_{s<i}\Lambda/d_s\le 2\Lambda/d$. Consequently
$$
 -\log m\lesssim H_0(M/R_0+R_0)+\Lambda/d\lesssim D_*
$$
with an absolute constant, since $H_0R_0=o(1)$. Fix $K$ in (24) above twice this absolute constant plus 1. The cost of one further derivative is $o(1)$, so (24) persists. This too forces an impossible sequence of reductions in positive degree. The proof of Theorem 1 is complete.

## The regular graph on 80 vertices

This construction uses the signed two-vertex blocks of #3172 and a smaller version of the degree balancing from [#3282, woud420-27](https://github.com/woud420/left-to-solve-biology/tree/1076df576aa25fce000dda6e0f8dd8ce240b24fa/evidence/ctln-target-free-clique-smallest-counterexample/woud420-27). Its signed matrix has just four coordinates and a quartic stability test. All symbols in this section are local.

Index 40 sites by $(p,j)$ with $p$ modulo 10 and $0\le j<4$. Each has two vertices indexed by $a$ modulo 2, numbered $2(4p+j)+a$ starting from zero. A site's class is $p+v_j$ modulo 10 where $v=(0,2,3,6)$. Its label within the class is 0 at $j=0,3$ and 1 at $j=1,2$. Thus each class has two sites of each label.

In the missing adjacency matrix $N$ a row is a target and a column is a source. Define
$$
 U_0=\{0,1,2,3,6\},\quad U_1=\{1,2,3,4,8\},\quad
 U_2=\{0,5,6,7,9\},\quad U_3=\{4,5,7,8,9\}.
$$
The target site $(q,i)$ reads the source site $(p,j)$ exactly when their class difference $a_0=p+v_j-q-v_i\bmod 10$ belongs to $U_i$ and the source label is 0 for $a_0\in\{0,4,6,7,8\}$ or 1 for all other differences.

Use a zero two-by-two block on every unread pair. On a read pair use the sign given by entry $i,j$ of
$$
 L_*=\begin{pmatrix}
 -1&1&1&1\\
 -1&0&-1&1\\
 -1&1&0&0\\
 -1&0&0&0
 \end{pmatrix}
$$
if $p=q$, and zero sign otherwise. Positive sign gives the identity, negative sign the exchange matrix. Zero sign gives identical rows, each selecting one column. For each source site alternate these last column choices in increasing target-site order $4q+i$, starting with column 0. The CTLN digraph has all arcs between distinct vertices except the indicated missing ones.

Each site reads ten sites. For each target label the two sets of offsets used by its sites partition the ten differences. Thus each source site is read ten times too, once per target label for each of five allowable offsets. Direct substitution shows that every nonzero entry of $L_*$ occurs on a read pair at equal $p,q$. Its column counts of nonzeros are $4,2,2,2$, all even, so alternating the zero signs balances both vertices at each source site. The only same-site reads are at $i=0$, with exchange blocks. This gives a zero diagonal and both missing degrees equal to 10.

The site-constant subspace has matrix $T$ of read pairs. It factors into a site-by-label matrix of requested labels and a label-by-site membership matrix, with a label identified by class and bit. Reversing the factors gives a matrix on 20 labels whose rows are identical within each target class. Indeed the two sites of each such label use every class offset once and that offset fixes the source bit. On vectors constant within classes the result is the sum of all ten class entries at every coordinate. Hence $T$ has just one nonzero eigenvalue, 10 and simple. The quotient by the site-constant subspace, using differences between the two vertices, has ten copies of $L_*$. Consequently
$$
 \det(XI-N)=(X-10)X^{39}(X^4+X^3+4X^2+2X+2)^{10}.
 \tag{31}
$$

At drive 1 the uniform activity is
$$
 a_*=\frac1{\varepsilon+10(\varepsilon+\delta)+80(1-\varepsilon)}.
$$
This solves every row of the full-support equations, with no off-support inequalities. Missing arcs imply a nonclique. On the uniform line $I-W=\varepsilon(I+t N+sJ)$ acts by $1/a_*$, and $J$ vanishes on the quotient by that line. For the quartic $f$ in (31), $18^4 f(-(\lambda+5)/18)$ is the characteristic polynomial of $-5I-18L_*$. It is Hurwitz by the exact test in the code. Thus $\Re\mu>-5/18$ for every eigenvalue of $L_*$, giving strict stability for every $2<t\le18/5$ and legal $s$. This proves Theorem 2. For comparison the program also verifies a negative third Hurwitz determinant at $t=91/25$, bounding the stability range of this graph from above.

### Exact computational certificate

Run `python3 -I run.py` with Python 3.12 and assertions enabled. The program uses only the standard library. It builds the entire missing graph, checks all row and column counts, looplessness and simplicity, and computes (31) directly by Newton identities from the traces of the first 80 powers. This polynomial computation is independent of the site decomposition.

For both rows of the following table it solves on the uniform line, checks positivity and all 80 drive-one equations by exact substitution, and forms the full rational monic characteristic polynomial of $-I+W$. It uses the uniform factor $\lambda+1/a_*$ and applies the affine substitution for $-\varepsilon I-(\varepsilon+\delta)N$ to the other 79 roots of (31).

| $\varepsilon$ | $\delta$ | $t$ | Activity |
|---|---|---|---|
| $1/4$ | $1/2$ | $3$ | $4/271$ |
| $25/43$ | $65/43$ | $18/5$ | $1/55$ |

Multiplying the roots by a common positive denominator gives integer coefficients and leaves strict Hurwitz stability unchanged. The program computes all 80 leading Hurwitz determinants on each complete polynomial by fraction-free elimination, checking their strict positivity. All arithmetic uses unbounded integers or rational numbers. The few numerical constants of the analytic proof checked in the program are independent of these finite tests.
