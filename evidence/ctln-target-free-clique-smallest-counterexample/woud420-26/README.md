# A power-law obstruction at arbitrary real CTLN weights

Let $t=1+\delta/\varepsilon$, $s=1/\varepsilon-1$ and $b=t/s$, so $t>2$ and $0<b<t(t-2)$ give the legal weights. Put $M=\min(b,t)$.

**Theorem 1.** Fix $0<\sigma_0\le1$. For all sufficiently large $t$ depending only on $\sigma_0$, at any legal real weights with $M\ge t^{\sigma_0}$, the number of active vertices in a stable counterexample to the target-free clique conjecture satisfies
$$
 n>t M^{9/20}.
$$
In particular $b\ge t$ gives $n>t^{29/20}$ eventually. No arithmetic restriction on the weights and no structural restriction on the directed graph is imposed.

Theorem 2 below also halves the earlier explicit balanced construction and supplies the exact finite checks. The interval $[1,1]$ is for part (b), existence at $(\varepsilon,\delta)=(1/4,1/2)$. Smaller examples at these weights are already known, including [PR #54](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/54) and [PR #138](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/138). This work concerns dependence on the weights. It makes no claim of improving the standard minimum or deciding the five-vertex question.

The following argument is related to [#2605, woud420-21](https://github.com/woud420/left-to-solve-biology/tree/9bd9de1ae18544e06cb62618f5a319aa7dbeb16f/evidence/ctln-target-free-clique-smallest-counterexample/woud420-21), which gave the earlier uniform lower bound $c t\sqrt{\log\log t}$. For polynomial-height rational ratios, [#3057, woud420-25](https://github.com/woud420/left-to-solve-biology/tree/9259bbd81859c52b6a080268d9d2572793795246/evidence/ctln-target-free-clique-smallest-counterexample/woud420-25) and [#2914, woud420-23](https://github.com/woud420/left-to-solve-biology/tree/a2cc0d7f705afdf2a32ec8bed4a7326415a197e0/evidence/ctln-target-free-clique-smallest-counterexample/woud420-23) give stronger estimates in several ranges. The problem here is to handle all the intervening real weights, even when several successive characteristic coefficients nearly vanish by arithmetic cancellation. The example in #3057 gives an upper bound $(1+o(1))bt$ when $b/\log t$ tends to infinity. The present exponent leaves a gap.

The proof follows a sequence of polynomials with strictly decreasing degrees. Three steps will be important.

* After shifting by the stability margin, the determinant is a product of positive-coefficient linear and quadratic factors. At a variable radius its weighted degree distribution is a sum of independent variables bounded by two. The resulting concentration, combined with integer cross-products, forces much stronger decay of the original high coefficients.
* Cancelling the top coefficient then kills most of the degree. We take a high derivative of the **reversed** polynomial to preserve the stability estimate down to scale $1/t$. The derivative order is chosen according to the size of one integer coefficient.
* The coefficient weights lost through differentiation are tracked explicitly. Even with these losses, a comparison at the original Perron zero, or an estimate from the number of missing arcs, bounds the surviving degree from below.

## Initial facts

Suppose the theorem fails along some sequence with $t\to\infty$. Write
$$
 \sigma=\log_t M,\qquad a=9\sigma/20,\qquad n\le t^{1+a},
 \qquad \sigma_0\le\sigma\le1.
$$
All asymptotic estimates are along this sequence. The constants may depend on $\sigma_0$.

Restrict the counterexample to its active vertices. A clique support would have equal activities by subtraction of its equations. An outside target would then have positive net input $\varepsilon$ times the common activity. So we have a full-support nonclique. Write $N_{ij}=1$ for a missing arc $j\to i$ between distinct active vertices, with zero in all other positions. Put
$$
 H=N+J/b,\qquad z=n/b,\qquad e=\mathbf1^TN\mathbf1,\qquad W_j=\mathbf1^TN^j\mathbf1,
$$
where $J=\mathbf1\mathbf1^T$. The scaled negative Jacobian is $(I-W)/\varepsilon=I+tH$, so every eigenvalue of $H$ has real part above $-1/t$. The positive equilibrium gives a positive vector $v$ solving $(I+tN)v=\mathbf1$, by dividing by the common positive right side. A zero row would imply $v_i=1$ and hence a zero column as well. Thus every nonisolated vertex has a predecessor in the missing graph. It contains a directed cycle and extending walks backwards gives $W_{j+1}\ge W_j\ge1$ for $j\ge1$.

Let $\rho=\lambda_1,\ldots,\lambda_p$ be the nonzero eigenvalues of $H$, with multiplicities, starting with its Perron root. We have $\rho>\operatorname{spr}(N)\ge1$ by strict entrywise comparison. Solve the Perron equation using $(\rho I-N)^{-1}$, then sum. This and the trace give
$$
 0<\frac{e}{b\rho}\le\gamma=\rho-z
 =\frac1b\sum_{j\ge1} W_j/\rho^j<\frac{p-1}{t},
 \qquad \sum_{j>1}|\Re\lambda_j|\le2p/t .
 \tag{1}
$$
By rank, $2\le p\le e+1$. If $z\ge\rho/2$ then $e\le2n\gamma$, and otherwise $\gamma>1/2$. In particular $n>t/2$.

### The number of missing arcs

We include a consequence of the fourth-coefficient argument from #2914. Along this sequence,
$$
 e> t^{0.498}\quad\text{eventually}.
 \tag{2}
$$
Suppose otherwise on a subsequence. Then $p\le e+1$, $\gamma=o(1)$, $z\ge\rho/2$. By the second trace and (1),
$$
 \operatorname{tr}N^2+\sum_{i>1}|\lambda_i|^2
 \le \rho^2-z^2-2e/b+8p^2/t^2 .
$$
If $\rho\le 2\sqrt e$, then $\rho^2-z^2\le4\sqrt e\,\gamma=o(1)$. Otherwise use $W_j\le e^2(\sqrt e)^{j-2}$ for $j\ge2$, from the Euclidean norms of the two degree vectors and $\|N\|_F=\sqrt e$. Then (1) gives
$$
 \rho^2-z^2-2e/b\le 2\rho\gamma-2e/b\le 4 e^2/(b\rho)=o(1).
$$
So there is no directed two-cycle eventually and the squared moduli off the Perron root sum to $o(1)$.

The third trace now gives
$$
 \operatorname{tr}N^3=\rho^3-z^3-3ze/b-3W_2/b+o(1).
$$
If $\rho\le 2\sqrt e$, use $\rho^3-z^3\le12e\gamma=o(1)$. Otherwise expanding $z=\rho-\gamma$ and using $e/b\le\rho\gamma$ gives
$$
 \rho^3-z^3-3ze/b-3W_2/b
 \le\gamma^3+\frac3b\sum_{j\ge3} W_j/\rho^{j-2}.
$$
A walk of length $2k+1$ is specified by its odd-numbered edges, so $W_{2k+1}\le e^{k+1}$. For length $2k+2$, take the $k$ alternating edges covering the first $2k$ vertices and the last two consecutive edges to get $W_{2k+2}\le e^k W_2$. Summing geometrically since $e/\rho^2<1/4$ gives a bound $O(e^2/n+e W_2/(b\rho^2))=O(e^2/n+e\gamma)=o(1)$ for the sum with its prefactor. Thus integrality rules out directed triangles as well.

Define
$$
 D(X)=\det(I+XN),\qquad E(X)=X\mathbf1^T\operatorname{adj}(I+XN)\mathbf1,\qquad
 F(X)=\det(I+XH)=D(X)+E(X)/b.
$$
Here $D,E$ are integral polynomials. We use subscripts for coefficients. Because there are no two- or three-cycles, $D_2=D_3=0$ and $D_4\le0$ by expansion in principal minors. Only four-cycles can contribute at degree four. The formal identity
$$
 bF=D\left(b+X\sum_{j\ge0}(-X)^j W_j\right)
$$
gives $bF_1=n,\ bF_2=-e,\ bF_3=W_2,\ bF_4\le-W_3$. Hence $p\ge4$. Pairing conjugate roots shows the fourth coefficient of $b(1+X/t)^p F(X/(1+X/t))$ is positive. Yet it is at most
$$
 -W_3+(p/t)W_2+n(p/t)^3+b(p/t)^4<0
$$
eventually, since $W_3\ge W_2\ge1$, $p\le1+t^{0.498}$, $n\le t^{1.45}$ and $b<t^2$. This proves (2).

## Setup for descending in degree

At step $i$ we have a polynomial $G$ of degree $d\ge1$, a parameter $\tau$ and positive weights $C_j$ for $0\le j\le d$, with
$$
 G_j=C_j P_j,\qquad P_j=\tau D_j+E_j/b.
 \tag{3}
$$
Here $C_0=1$, $m=C_1$. Initially $i=0$, $d=p$, $G=F$, $\tau=1$, and all $C_j=1$. A reduction from degree $d_s$ at an earlier step $s$ used an integer $k_s$ with $0\le k_s\le d_s/4$ and retained degree $d_{s+1}$ with
$$
 d_{s+1}/d_s\le (1-k_s/d_s)^{12},\qquad d_{s+1}/d_s\le1/3 .
 \tag{4}
$$
The weights are
$$
 C_j=\prod_{s<i}\binom{d_s-k_s}{j}\bigg/\prod_{s<i}\binom{d_s}{j},
 \qquad m=\prod_{s<i}(1-k_s/d_s).
$$
The empty products are 1. Then
$$
 d\le m^{12}p,\qquad
 (c m)^j\le C_j\le m^j
 \tag{5}
$$
for an absolute $c>0$. For the last estimate, a factor in the ratio of binomials is $(d_s-k_s-h)/(d_s-h)$, $0\le h<j$. Compared with $1-k_s/d_s$, its log differs by $O(h/d_s)$ since $h<d_s/3$ and $k_s\le d_s/4$. Sum over $h$ and use $\sum_{s<i}1/d_s=O(1/d)$.

Use three additional inductive bounds, all valid initially,
$$
 \begin{aligned}
 m&\ge t^{-a/10},\\
 \sum_{j=0}^d |P_j-F_j|+\sum_{j>d}|F_j|
     &\le i\,t^{-t^{0.0005}},\\
 \Re\mu_j&\ge -r,\qquad r=t^{-1}(1+1/\log^2 t)^i .
 \end{aligned}
 \tag{6}
$$
Here $\mu_j$ are the $d$ roots of $w^dG(-1/w)$, so $G=G_0\prod_j(1+\mu_j X)$. By (4) there can be only $O(\log t)$ steps. Hence $r\le 2/t$, and $\tau=P_0$ differs from 1 by less than every inverse power of $t$. All estimates below are uniform over the steps. Equivalently one may choose an arbitrary step on each member of the supposed sequence and use the same estimates along these choices.

### A degree bound at every step

Since $D_1=0$, the sum of the real parts of $\mu_j$ is $Z=m z/\tau>0$. Their negative parts sum to at most $dr$. The coefficient $G_2$ is strictly negative, since $P_2= -\tau\operatorname{tr}(N^2)/2-e/b<0$ when present. A truncation after degree one cannot satisfy (6) since $F_2\le-e/b\le-t^{-2}$, and initially $p\ge2$. Thus
$$
 \sum\mu_j^2-Z^2=-2G_2/G_0\ge c_1 m^2 e/b
 \tag{7}
$$
for an absolute $c_1>0$. Writing $x_j=\Re\mu_j$ and $y_j=\Im\mu_j$, we have
$$
 \sum y_j^2\le (Z+dr)^2+d r^2-Z^2=O((Z+dr)dr).
$$
After omitting one root,
$$
 \sum|\mu_j|^2=O((Z+dr)dr).
 \tag{8}
$$
Indeed if $Z\le 2dr$ this holds even without an omission by the bound on the real parts. Otherwise $x_{\max}(Z+dr)+dr^2\ge Z^2$ implies $x_{\max}\ge Z-O(dr)$, so the other real parts have absolute sum $O(dr)$.

Suppose $z\ge\rho/2$. If $dr\le Z$ then (7) yields $e\le C n d/(m t)$. If $dr>Z$, then $d\ge c_2 m zt$ and $e\le2n\gamma\le2nz$ gives the same bound. Consequently
$$
 d\gtrsim m p/t^a,\qquad e/d\lesssim t^a/m
 \tag{9}
$$
in this case, since $e\ge p-1$. Also (2) and (6) imply $d\gtrsim t^{0.498-1.1a}\ge t^{0.003}$ up to a constant.

If $z<\rho/2$, we instead claim
$$
 d\gtrsim mt\rho .
 \tag{10}
$$
Suppose along a subsequence of steps $d/(mt\rho)\to0$. Then $Z\le (1/2+o(1))m\rho$ and $dr=o(m\rho)$. As in the proof of (8), after omitting a root with largest real part, the others have total absolute real parts $O(dr)$ and sum of squared moduli $o(m^2\rho^2)$. The omitted root has modulus $O(m\rho)$. For each fixed constant $A$, pairing conjugate roots in the product of $G$ gives
$$
 \sum_{j\ge2}|G_j| \big(A/(m\rho)\big)^j=o(1).
$$
To see this, bound coefficients by multiplying the absolute-coefficient versions of the factors. For a pair use the linear cost $2|\Re\mu|A/(m\rho)$ and quadratic cost $|\mu|^2 A^2/(m\rho)^2$. If the omitted root is real, the product excluding it has constant coefficient 1 and all other terms total $o(1)$ in this bound. If nonreal, its partner lies among the remaining roots, so its own modulus is $o(m\rho)$ and the whole product has nonconstant terms of total size $o(1)$.

Take $A=1/c$ from (5). Then $\sum_{j=2}^d |P_j|\rho^{-j}=o(1)$. Since $\rho>1$, (6) implies
$$
 0=F(-1/\rho)=1-z/\rho+o(1),
$$
contradicting $z<\rho/2$. This proves (10). In particular $d\gtrsim m p/t^a$ since $p\le n\le t^{1+a}$, and $d\gtrsim t^{0.955}$.

Combining the cases, eventually at every step
$$
 d\ge t^{0.001},\qquad d\gtrsim m p/t^a,\qquad
 m\gtrsim t^{-a/11}.
 \tag{11}
$$
For the last inequality use $d\le m^{12}p$. Thus after multiplying $m$ by any further factor between $3/4$ and 1, the first bound of (6) will still hold, since $a$ stays bounded away from zero.

## Coefficient estimates and concentration

For $0\le j\le d$ we have
$$
 |D_j|\le t^{u j+o(d)},\qquad |P_j|\le t^{-v j+o(d)},
 \qquad u=0.55 a,\quad v=(\sigma-1.1a)/2.
 \tag{12}
$$
Thus $u\le0.2475$ and $v-u=0.005\sigma\ge0.005\sigma_0$.

For $D$ we use a matrix similar to $N$ with squared Frobenius norm $O(dt^{1.1a})$. If $z\ge\rho/2$ use $N$ itself by (9). Otherwise take a positive Perron vector $w$ of $H$. The similar matrix with entries $N_{ij}\sqrt{w_j/w_i}$ has squared norm in row $i$ at most $\rho$ since $N$ is binary and $Nw\le\rho w$. The total is at most $n\rho\lesssim d t^a/m$ by (10). Thus in both cases, applying Hadamard's row bound to the determinant on the circle $|X|=t^{-u}$ gives a bound $\exp(O(d))$ since the diagonal vanishes. This proves the first part of (12) by Cauchy's inequality.

For $G$ we have $Z+dr\lesssim m t^{1+a-\sigma}$, since $z=n/b$, $d\le mp$ and $p\le n$. On the circle $|X|=t^v/m$, the product of the factors other than the one omitted in (8) is bounded in modulus by
$$
 \exp\left(\frac{t^v}{m}\sqrt{d\sum_{\rm others}|\mu_j|^2}\right)\le\exp(O(d))
$$
by (8), (6) and $2v=\sigma-1.1a$. The omitted root costs only a polynomial factor in $t$ by the bounds on all real and imaginary parts above. Cauchy's inequality followed by (5) proves the second part of (12), using $\log t=o(d)$.

### Stronger decay from varying the radius

We claim uniformly for $0\le j\le d$ that
$$
 |G_j|t^j\le t^{o(d)}.
 \tag{13}
$$
Form
$$
 S(X)=(1+rX)^d G(X/(1+rX))=G_0\prod_{j=1}^d (1+(\mu_j+r)X).
$$
The real linear factors and the quadratic factors from conjugate pairs have nonnegative coefficients by (6). For $y\ge0$ normalize the weights $S_k y^k$ by their sum $S(y)$ to get a probability distribution on the indices. This is the distribution of a sum of independent variables in $\{0,1,2\}$, one for each factor with its own weights normalized. Its mean $h(y)$ is continuous, $h(0)=0$, and the variance is at most $4d$.

Fix $0<\delta_0<1$ and put $Y=t^{1-\delta_0}$. Suppose $h(Y)\ge c_0 d$ along a subsequence for a constant $c_0>0$. For each fixed $s\in(0,c_0]$ choose a $y\le Y$ with $h(y)=sd$. Some $k$ within $d^{2/3}$ of the mean satisfies $S_k y^k\ge S(y)/(2(d+1))$ by Chebyshev's inequality. We will find $j=(s+o(1))d$ with
$$
 |G_j|y^j\ge S(y)\exp(-o(d)).
 \tag{14}
$$

Indeed in
$$
 S_k y^k=\sum_{j=0}^k\binom{d-j}{k-j}(ry)^{k-j}G_j y^j
$$
each $|G_j|y^j\le(1+ry)^d S(y)$ by the inverse substitution with $-r$. Terms with $k-j>d/\sqrt{\log t}$ contribute at most $2^{d+1}(1+ry)^d(2t^{-\delta_0})^{d/\sqrt{\log t}} S(y)$ in modulus, negligible against $S(y)/(d+1)$. The remaining absolute weights sum to at most $(1+ry)^d$ times $d+1$, which is $\exp(o(d))$. This proves (14). In particular $|P_j|\ge t^{-j-o(d)}$ since $C_j\le1$, $y\le t$, $S(y)\ge G_0\ge1/2$.

By (3), for any two indices
$$
 b(D_h P_j-D_j P_h)=D_h E_j-D_j E_h\in\mathbb Z.
 \tag{15}
$$
At every index chosen by (14), $D_j\ne0$ since otherwise $bP_j=E_j$ would be a nonzero integer tending to zero by (12). Choose a finite chain of constants $s$ from $c_0$ down to $s_*<0.001\sigma_0 c_0$ with ratios of successive larger to smaller constants at most $1+0.005\sigma_0$. For consecutive selected indices $h,j$, both products in (15) have modulus at most $t^{-c_3 d}$ for some $c_3>0$. This follows from (12), $u\le0.2475$, $v-u\ge0.005\sigma_0$, and the ratio bound. Thus the integer is zero since $b<t^2$, so all the ratios $P_j/D_j$ are equal along the chain.

Let $h$ be the index selected at $c_0$ and $j$ at $s_*$. Using $|D_h|\ge1$ gives
$$
 t^{-j-o(d)}\le|P_j|\le |P_h||D_j|\le t^{-vh+u j+o(d)},
$$
impossible since $v\ge0.005\sigma_0$ and $(1+u)s_*<0.005\sigma_0 c_0$. This proves $h(Y)=o(d)$.

Any factor of $S$ with value at $Y$ greater than 2 has expected degree at least $1/2$. Thus only $o(d)$ factors can be that large, and each is bounded by a fixed power of $t$ using the root bounds from (7), (8). The other factors cost at most $2^d$, giving $S(Y)\le t^{o(d)}$. The inverse substitution gives $|G_j|Y^j\le(1+rY)^d S(Y)\le t^{o(d)}$. Since this holds for every fixed $\delta_0>0$, (13) follows by taking a limsup of the maximum logarithm divided by $d\log t$.

## The reduction and its stability

From (5), (6) and (13), $|P_j|\le t^{-0.955j+o(d)}$. In particular $D_d\ne0$ by integrality of $E_d$ and $P_d\ne0$. Define
$$
 \theta=\frac{\log_t|D_d|}{d},\qquad
 \omega=P_d/D_d,\qquad U_j=P_j-\omega D_j\quad (0\le j\le d).
$$
Thus $0\le\theta<1/4$ eventually by (12). Let $\ell$ be the largest $j$ with $U_j\ne0$. Then $1\le\ell<d$ since $U_1=z$ and $U_d=0$. Equation (15) gives
$$
 1\le b\,|D_d P_\ell-D_\ell P_d|
 \le b\big(t^{\theta d-0.955\ell+o(d)}
       +t^{0.2475\ell-0.955d+o(d)}\big).
$$
Consequently $\ell/d\le\theta/0.955+o(1)$.

Choose $h=\lfloor40\theta\rfloor\in\{0,\ldots,9\}$ and put
$$
 q=(43-4h)/200,\qquad k=\lceil qd\rceil .
$$
The elementary inequalities
$$
 (h+1)/38<(1-q)^{12},\qquad
 0.2475-h/40-1.2025q<0
 \tag{16}
$$
hold in all ten cases, also checked exactly in the program. As $\ell/d<(h+1)/38$ eventually, this gives $k\le d/4$ and (4) for the new degree $\ell$.

Replace $\tau$ by $\tau-\omega$, so the new $P_j$ are $U_j$ for $j\le\ell$. By (12) and (13),
$$
 \sum_{j=0}^d|\omega D_j|\le t^{-0.7d}
$$
eventually. The terms $U_j$ for $\ell<j\le d$ are zero, so this bounds the increase of the error in (6) as well. It is below $t^{-t^{0.0005}}$ by (11).

The new polynomial is specified by multiplying the weights by the ratios in (5) from this derivative step, that is
$$
 G^{\rm new}_j=C_j\frac{\binom{d-k}j}{\binom dj} U_j,\qquad 0\le j\le\ell.
$$
By (11) the bound on $m$ in (6) persists. We need to show the root condition persists too.

Write $f(w)=w^d G(-1/w)$, and differentiate $k$ times, dividing by $d!/(d-k)!$. Denote the resulting polynomial by $f_k$. Then
$$
 f_k(w)=\sum_{j=0}^{d-k}\frac{\binom{d-k}j}{\binom dj}G_j(-1)^j w^{d-k-j}.
$$
Every root $\zeta$ of $f_k$ has real part at least $-r$ by Gauss-Lucas. By (13),
$$
 \prod_{\zeta}\max(1,t|\zeta|)\le t^{o(d)}.
$$
Indeed apply Jensen's formula on the unit circle to $t^{d-k} f_k(w/t)$, whose coefficient sum in absolute value is at most $t^{o(d)}$ and whose leading coefficient $G_0$ is at least $1/2$.

On the whole half-plane $\Re w\le -r(1+1/\log^2 t)$ one has $|w-\zeta|\ge1/(t\log^2t)$ and hence $|w|\le |w-\zeta|(1+t\log^2t\,|\zeta|)$. Multiplying over the roots gives
$$
 |f_k(w)|\ge |w|^{d-k} t^{-o(d)}.
 \tag{17}
$$
On replacing $P_j$ by $U_j$ in this derivative, the coefficient changes satisfy for $0\le j\le d-k$
$$
 \begin{aligned}
 t^j C_j |\omega D_j|
 &\le t^{-(1+\theta)d+(1+0.2475)j+o(d)}m^{j-d}\\
 &\le t^{(-0.955-\theta)d+1.2025j+o(d)}\\
 &\le t^{(0.2475-h/40-1.2025q)d+o(d)} .
 \end{aligned}
$$
The first line uses $|\omega|=|G_d|/(C_d |D_d|)$, (5), (12) and (13). The second uses $m\ge t^{-a/10}\ge t^{-0.045}$. The exponent is bounded above by a negative constant times $d$ by (16). As $|w|\ge1/t$ and the binomial ratios are at most 1, the entire change is smaller than (17). The resulting polynomial
$$
 w^{d-k}G^{\rm new}(-1/w)
$$
therefore has no root in this half-plane. Its extra zeros at zero do not affect the assertion. This proves the last bound of (6) at the next step.

## Conclusion

Every step satisfying the stated conditions gives another step satisfying the same conditions at a strictly smaller positive degree. All estimates hold for sufficiently large $t$ uniformly in the steps by (4), (6) and (11). Thus a sequence of counterexamples as assumed is impossible, proving the theorem.

## A balanced construction and exact examples

Here is also a constructive upper bound with equal incoming and outgoing degrees. We give the details both to specify the numerical witnesses and to distinguish the argument from the lower bound above. Symbols within this section are local.

**Theorem 2.** For every $t>2$ and each integer $m\ge\lceil5t/2\rceil-1$, one graph on $8m^2$ vertices has a strictly stable uniform full-support nonclique equilibrium for every legal $b$ at that $t$. Both its missing indegree and missing outdegree equal $4m$.

This improves the finite balanced construction of [#2605, woud420-21](https://github.com/woud420/left-to-solve-biology/tree/9bd9de1ae18544e06cb62618f5a319aa7dbeb16f/evidence/ctln-target-free-clique-smallest-counterexample/woud420-21) from $16\lceil5t/2\rceil^2$ to $8(\lceil5t/2\rceil-1)^2$. It uses that work's Walecki decomposition and the two-by-two signed path blocks from [#2549, woud420-20](https://github.com/woud420/left-to-solve-biology/tree/35ebced287a40f110a4f90611c74c5a9cfbafd75/evidence/ctln-target-free-clique-smallest-counterexample/woud420-20). The new step is a single kind of extra block from the starts of the paths into depth three. It fixes the parity needed to balance the columns and becomes strictly triangular between two copies of the paths. For general graphs without the requirement of equal outdegrees, [#2616, woud420-22](https://github.com/woud420/left-to-solve-biology/tree/7596f7f3f1ac7b80132ece49919d61ddc734c0eb/evidence/ctln-target-free-clique-smallest-counterexample/woud420-22) already has a stronger asymptotic upper coefficient of 2.

### Sites and paths

Let $g=2m$. Use $2m$ paths indexed by $p$ modulo $g$, each with $m$ sites indexed by depth $j=0,\ldots,m-1$. Site $u=(p,j)$ has label
$$
 v(u)=p+(-1)^j\lceil j/2\rceil\pmod g
$$
and uses the label set
$$
 B_u=\{v(u)-(-1)^j j,\ v(u)-(-1)^j(j+1)\}\pmod g.
$$
Let $T_{uc}=1$ exactly when $v(c)\in B_u$. Each row of $T$ has $2m$ entries equal to one, and each column has two such entries at each depth, hence $2m$ as well. At a fixed label the sets $B_u$ as the depth varies partition all labels. Indeed the offsets from that label are successively $\{0,-1\},\{1,2\},\{-2,-3\},\ldots$, giving $2m$ consecutive integers. Therefore $T^2=2J$ by choosing either intermediate label and then its unique depth allowing the final label. Also $T$ links consecutive sites on each path in both directions, and has diagonal ones only at the starts.

### From signed blocks to missing arcs

Set
$$
 A=\begin{pmatrix}1&1\\1&-1\end{pmatrix},\qquad
 C=\begin{pmatrix}0&0\\1&1\end{pmatrix}.
$$
Define a matrix $L$ in two-by-two site blocks. Put $-I_2$ on the diagonal at each start. In each path row of depth $j$ put $A$ in the column at depth $j+1$ and $-A$ in the column at depth $j-1$, whenever present. Finally put $C$ in the row of $(p,3)$ and the column of $(p+1,0)$ for each $p$. All other entries vanish. Every specified block lies on the support of $T$, including the last since $p+1\in B_{(p,3)}$.

A site comprises two groups indexed by a bit, and a group has two vertices indexed by another bit. For each target and source group at sites $u,c$ with $T_{uc}=1$, use the corresponding entry of $L_{uc}$ as follows. The two-by-two block of the missing-arc adjacency matrix $N$ on these groups is

* $I_2$ for sign $+1$,
* the exchange matrix for sign $-1$,
* a matrix with identical rows, each selecting one column, for sign zero.

For each source group alternate the two column choices on zero signs in increasing order of target site and target group. This balances their contributions. Indeed a source group has $4m$ available target groups. At a start, precisely four are signed, one on the diagonal, two on its path neighbor and one in the extra block. At an interior site four are signed, and at the last site two are signed. Thus the remaining slots have even count. Outside the support of $T$ put zero blocks. Both degree sums of $N$ equal $4m$. The diagonal vanishes by the exchange rule at the starts. The graph contains exactly the other arcs between distinct vertices.

### Verifying the full spectrum

Let $\mathcal K=I+tN+sJ=(I-W)/\varepsilon$ and $n=8m^2$. Each vertex has the same drive-one activity
$$
 x^*=\frac{1+s}{1+4mt+sn}>0.
$$
The subspace constant within each group is invariant for $N$, with matrix $T\otimes J_2$. On the uniform line this gives eigenvalue $4m$, and the square maps into that line by $T^2=2J$. All remaining eigenvalues on this subspace are zero. On the quotient by the group-constant subspace, represented by differences between the two vertices in each group, the induced matrix is $L$ by the block rules. The term $sJ$ acts as $sn$ on the uniform line and vanishes on the quotient by that line.

For each site use the basis matrix $Y_j=A$ at even depth and $Y_j=2I_2$ at odd depth. Since $A^2=2I_2$, the transformed path blocks become scalar with coefficient $c_j=2$ for even target depth and $c_j=1$ for odd target depth, retaining their original signs. The extra block becomes
$$
 Y_3^{-1}CY_0=\begin{pmatrix}0&0\\1&0\end{pmatrix}.
$$
Ordering the first components of all paths before their second components therefore gives a block triangular matrix. Its $4m$ diagonal blocks are copies of the $m$-by-$m$ matrix $R_m$ with first diagonal entry $-1$ and all other diagonal entries zero, and with entries $-c_j,c_j$ immediately to the left and right of the diagonal in row $j$, when present.

In particular the characteristic polynomial of the scaled Jacobian $-\mathcal K$ is
$$
 (\lambda+1+4mt+sn)(\lambda+1)^{4m^2-1}
 \det((\lambda+1)I_m+tR_m)^{4m}.
 \tag{18}
$$
This fixed point has full support, so no off-support tests are needed, and the missing arcs make it a nonclique.

### Bound on the path roots

It suffices that every eigenvalue $-y$ of $R_m$ satisfy $\Re y<1/t$. When $\Re y>0$, write $y=\sqrt2(w-w^{-1})$, $w=\exp(u+\mathrm i\phi)$ with $u>0$ and $\cos\phi>0$. Indeed the two roots of the quadratic in $w$ have product $-1$ and none has modulus one for $\Re y>0$. The zero-diagonal tridiagonal determinants satisfy $F_0=1,\ F_1=y,\ F_j=yF_{j-1}+2F_{j-2}$. Thus
$$
 F_j=2^{j/2}\frac{w^{j+1}-(-1/w)^{j+1}}{w+1/w}.
$$
The eigenvalue equation $F_m-F_{m-1}=0$ gives, with $q=1/\sqrt2$,
$$
 w^m(w-q)=(-1/w)^m(-1/w-q).
$$
Consequently
$$
 e^{2mu}\le\frac{e^{-u}+q}{e^u-q}\le\frac{1+q}{1-q}.
$$
In fact multiplying the middle quantity by $e^{2u}$ still gives at most $(1+q)/(1-q)$, since $(1-q)e^u+(1+q)e^{-u}\le2$ for $1\le e^u\le(1+q)/(1-q)$, a range ensured by the first bound. Hence
$$
 (m+1)u\le\log(1+\sqrt2)=\operatorname{arsinh}(1).
$$
Put $a_0=8814/10000$. The program checks $\sinh(a_0)>1$ by the first five positive terms, and $2\sqrt2 a_0/(1-a_0^2/(6\cdot7^2))<5/2$ by squaring. For $m+1\ge7$, use $\sinh x\le x/(1-x^2/6)$ for $0\le x\le1$ by the ratios in its series. This gives $\Re y\le2\sqrt2\sinh u<5/(2(m+1))\le1/t$. The remaining case $m=5$ has $t\le12/5$ and the program verifies the strict path test at $12/5$, which suffices throughout that range. This proves Theorem 2.

## Direct exact replay

Run `python3 -I run.py` in Python 3.12 with assertions enabled. No third-party libraries are needed. All numerical tests use unbounded integers and exact rational arithmetic. The program checks the ten pairs of inequalities (16) in Theorem 1 and the constants just used in Theorem 2. The general arguments above are analytic, separate from the finite instances below.

| $m$ | $t$ | $b$ | Vertices | $(\varepsilon,\delta)$ | Activity |
|---|---|---|---|---|---|
| 5 | $12/5$ | $1/2$ | 200 | $(5/29,7/29)$ | $29/5045$ |
| 6 | 3 | 1 | 288 | $(1/4,1/2)$ | $4/937$ |
| 16 | 7 | 21 | 2,048 | $(3/4,9/2)$ | $4/3395$ |
| 39 | 16 | 223 | 12,168 | $(223/239,3345/239)$ | $239/751519$ |

The second and third examples are below the sufficient bound on $m$ and are verified directly. The program checks all entries via explicit parent lists, including the zero diagonal, the row and column sums and the full-support equations. It recovers the group-constant and difference actions from those lists, checks $T^2=2J$ and verifies every block after the basis changes. It then checks all the factors of (18). For rational $t=p/q$ the path determinant is scaled by $q^m$. It is computed by the tridiagonal recurrence (each new step after the first multiplies the preceding polynomial by $q(1+\lambda)$ and adds $2p^2$ times the one before that), then independently checked by Newton identities applied to powers of $qI+pR_m$. All leading Hurwitz determinants are checked strictly positive by fraction-free elimination on each distinct factor. The Routh-Hurwitz criterion proves strict stability, unchanged by the positive scaling $\varepsilon$.
