# A pointwise lower bound and balanced quadratic examples for CTLNs

For legal weights write $t=1+\delta/\varepsilon$, $s=1/\varepsilon-1$, and $b=t/s$. Then $t>2$ and $0<b<t(t-2)$, and conversely. Let $n_{\min}(t,b)$ denote the minimum order of a counterexample to the target-free clique conjecture at these weights.

**Theorem 1.** There are absolute constants $c>0$ and $t_0$ such that for every real $t\ge t_0$ and **every** legal $b$,
$$
 n_{\min}(t,b)\ \ge\ c\,t\sqrt{\log\log t}.
$$
In fact the bound applies to the support size. In particular even the infimum over legal weights at fixed $t$ grows superlinearly. There is no restriction on arithmetic height, degrees, spectral multiplicities or equality of activities.

**Theorem 2.** For each integer $m\ge5t/2$, a single digraph on $16m^2$ vertices with equal constant indegree and outdegree has a strictly stable, uniform, full-support nonclique equilibrium simultaneously for all legal $b$ at that $t$. Dropping the outdegree condition gives examples at every larger order. Thus
$$
 \sup_b n_{\min}(t,b)\le 16\lceil5t/2\rceil^2,
$$
reducing the asymptotic upper coefficient from 800 to 100.

**Theorem 3.** The lower coefficient in the quadratic regime can also be improved. Any sequence of stable counterexamples with $t\to\infty$ has support size $n$ satisfying
$$
 \liminf n/t^2\ \ge\ 57/32
$$
in either of the following situations.

* All activities on the support are equal. The weights may be arbitrary real legal weights.
* For some fixed $C\ge2$, the ratios $b=u/v$ are rational in lowest terms and satisfy $u\le t^C$, $b\ge t^{2-1/(2C+3)}$. Activities may be unequal.

For example the second case includes every legal integer $b\ge t^{13/7}$. Such choices exist for all sufficiently large real $t$. Thus together the bounds give
$$
 \frac{57}{32}\ \le\ \liminf_{t\to\infty}\frac{\sup_b n_{\min}(t,b)}{t^2}
 \ \le\ \limsup_{t\to\infty}\frac{\sup_b n_{\min}(t,b)}{t^2}\ \le\ 100.
$$

The earlier bounds in [#2471, woud420-17](https://github.com/woud420/left-to-solve-biology/tree/c19ef4a3b7d428e4ab08d2cdabf434b42d682322/evidence/ctln-target-free-clique-smallest-counterexample/woud420-17), [#2532, woud420-19](https://github.com/woud420/left-to-solve-biology/tree/bc8a68e3925d57f762b9bffcc2fb748f78fc7754/evidence/ctln-target-free-clique-smallest-counterexample/woud420-19) and [#2549, woud420-20](https://github.com/woud420/left-to-solve-biology/tree/35ebced287a40f110a4f90611c74c5a9cfbafd75/evidence/ctln-target-free-clique-smallest-counterexample/woud420-20) include linear growth everywhere and quadratic growth in the worst case and under uniform activity. The new pointwise lower bound handles real weights arbitrarily close to cancellations of characteristic coefficients. Whether one can obtain a quadratic lower bound everywhere remains open.

Further predecessors for the construction include [#2395, woud420-16](https://github.com/woud420/left-to-solve-biology/tree/5723164d36115a7aad8eba7fb97c6001aa541299/evidence/ctln-target-free-clique-smallest-counterexample/woud420-16), [#2513, woud420-18](https://github.com/woud420/left-to-solve-biology/tree/f1e9eb37990e7182c2853d637d107e06633d1a8f/evidence/ctln-target-free-clique-smallest-counterexample/woud420-18), and [PR #281](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/281).

The certified interval $[1,1]$ answers part (b) affirmatively. The exact checker constructs three examples at the standard weights $(\varepsilon,\delta)=(1/4,1/2)$ with drive 1. Smaller examples are known, including [PR #54](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/54) and the standard-parameter work in [PR #138](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/138). The new results concern the dependence on weights. They do not claim a new standard minimum or address the five-vertex Lean question.

## Proof of Theorem 1

Suppose for contradiction that there is a sequence of counterexamples with $t\to\infty$ and active size $n$ satisfying
$$
 L=\log\log t,\qquad B=n/t=o(\sqrt L).
$$
All logarithms are natural. All asymptotic estimates below are along this sequence.

Restrict each counterexample to its active vertices. A clique support has a common activity $a$ by the fixed point equations. With $n$ active vertices the drive is $[1+(n-1)(1-\varepsilon)]a$. An outside target receiving every arc from that clique would have positive input $\varepsilon a$, which is impossible. Thus we have full-support noncliques.

Use $N_{ij}=1$ when $i\ne j$ and $j\to i$ is missing, and zero otherwise. Write $J=\mathbf1\mathbf1^T$ for the all-ones matrix. Set
$$
 A=N+J/b,\qquad z=n/b,\qquad
 F(X)=\det(I+XA),\qquad p=\deg F .
$$
The scaled negative Jacobian is $(I-W)/\varepsilon=I+tA$, so each nonzero eigenvalue $\lambda_i=x_i+\mathrm i y_i$ of $A$ has $x_i>-1/t$. We count these $p$ eigenvalues with multiplicities. Their sum is $z$.

At the positive equilibrium $(I+tN)v$ is a strictly positive constant vector. Normalize it to $\mathbf1$. A zero row implies $v_i=1$ and then column $i$ must be zero. Thus the nonisolated missing graph has positive indegree at every vertex and contains a directed cycle. The spectral radius $\nu$ of $N$ is at least 1. By strict entrywise comparison the Perron eigenvalue $\rho=\lambda_1$ of $A$ satisfies $\rho>\nu$.

Put $e=\sum_{ij}N_{ij}$ and $\gamma=\rho-z$. The Perron equation, solved for a positive eigenvector using $(\rho I-N)^{-1}$ and summed, gives
$$
 \gamma=\frac1b\sum_{j\ge1}\frac{\mathbf1^T N^j\mathbf1}{\rho^j}
 \ \ge\ \frac{e}{b\rho},\qquad
 \gamma\ge\frac{\nu}{b(\rho-\nu)} .
$$
The second bound uses the fact that the sum of entries of $N^j$ dominates its spectral radius $\nu^j$. Thus $\gamma>0$, $p\ge2$, and the trace gives $\gamma<(p-1)/t$. Also $p-1\le e$ by the rank bound. If $z\ge\rho/2$ then $\gamma\ge e/(2n)$, and otherwise $\gamma>\rho/2>1/2$. Consequently
$$
 \frac{p-1}{2n}\le\gamma<\frac{p-1}{t},\qquad
 n>t/2,\qquad \sum_{i>1}|x_i|\le 2p/t.
 \tag{1}
$$
For the last estimate, the negative parts off the Perron root sum to at most $(p-1)/t$ and the positive parts sum to less since their signed sum is $-\gamma$.

### Size parameters and integer polynomials

When $z\ge\rho/2$, define $K=\max(1,e/p)$. In the other case define $K=1$. In the first case $e\le2n\gamma\le 2Bp$ and $e\ge p-1$. In the second case $\gamma>1/2$ and $p\le n$. In both,
$$
 1\le K=o(\sqrt L),\qquad \gamma\ge\frac{Kp}{4Bt}.
 \tag{2}
$$
Our goal will be to show $\gamma=O(Kp/(t\sqrt L))$.

Let $D(X)=\det(I+XN)$ and $E(X)=X\mathbf1^T\operatorname{adj}(I+XN)\mathbf1$. Rank-one expansion gives
$$
 bF=bD+E,\qquad \chi=\frac F{1+z}=\frac{bD+E}{b+n}.
 \tag{3}
$$
Use subscripts for coefficients in increasing powers of $X$. Crucially, $D_j,E_j$ are integers.

We first prove
$$
 \log t=O(Kp).
 \tag{4}
$$
Only $p\le\sqrt t$ needs attention. Here $\gamma=o(1)$, hence $z\ge\rho/2$ and $e\le Kp$. After deleting all isolates let $N_*$ be the matrix on the remaining $a\le 2e$ vertices. Block decomposition gives
$$
 E(X)=(n-a)XD(X)+X\mathbf1^T\operatorname{adj}(I+XN_*)\mathbf1 .
$$
At $X=-1/\nu$, $D(X)=0$ so $E(X)=a\det(I+X(N_*+J_a/a))$ with $J_a$ the all-ones matrix of order $a$. For any complex matrix $M$,
$$
 |\det(I+M)|\le
 \exp\big(\Re\operatorname{tr} M+\tfrac12\|M\|_F^2\big).
 \tag{5}
$$
This follows from Hadamard's row bound and $1+u\le\exp(u)$ applied to squared row norms. Since $|X|\le1$, $\|N_*\|_F^2=e$, $\operatorname{tr}N_*=0$ and $\|J_a/a\|_F=1$, this gives $|E(-1/\nu)|\le\exp(O(Kp))$. In the other direction, (1) gives
$$
 \prod_{i>1}|1-\lambda_i/\nu|\ge
 \prod_{i>1}(1-\max(x_i,0)/\nu)\ge1-p/t.
$$
Hence by (3) and the Perron gap bound,
$$
 |E(-1/\nu)|=b|F(-1/\nu)|
 \ge b(\rho-\nu)(1-p/t)/\nu\ge (1-p/t)/\gamma\ge t/(2p).
$$
This proves (4), in particular $p\to\infty$.

### Spectral estimates

Separate two cases. In the first, $p\le\sqrt t$ or $z<\rho/2$. We claim
$$
 \sum_{i>1}|\lambda_i|\le p\,t^{-1/5}
 \tag{6}
$$
eventually. If $z<\rho/2$, then $p>t/2$ and $z<\gamma\le B$. The trace of $A^2$ is nonnegative, so
$$
 \sum_i y_i^2\le\sum_i x_i^2\le(z+p/t)^2+p/t^2=O(B^2).
$$
The claim follows by Cauchy-Schwarz. Otherwise $p\le\sqrt t$, $e\le Kp$, and
$$
 \sum_{i>1} y_i^2
 \le \rho^2-z^2-2e/b+4p^2/t^2
$$
by (1) and $\operatorname{tr}(A^2)=z^2+2e/b+\operatorname{tr}(N^2)$. If $\rho\le2\sqrt e$ then $\rho^2-z^2\le 4\sqrt e\,p/t$. If $\rho>2\sqrt e$, write $W_j=\mathbf1^TN^j\mathbf1$. For $j\ge2$, $W_j\le e^2(\sqrt e)^{j-2}$ by the operator norm bound $\|N\|\le\sqrt e$ and the two degree vectors having Euclidean norm at most $e$. The Perron series gives
$$
 \rho^2-z^2-2e/b\le 2\rho\gamma-2e/b
 =\frac2b\sum_{j\ge2} W_j/\rho^{j-1}
 \le\frac{4e^2}{b\rho}\le\frac{4e^2}{n}.
$$
Thus $\sum_{i>1}y_i^2/p=O(K^2/\sqrt t)$ in either case, by (1). Cauchy-Schwarz and (1) give (6).

In the second case $p>\sqrt t$ and $z\ge\rho/2$, hence $e\le Kp$. We claim
$$
 \sum_{i>1}\log(1+y_i^2)=O(Kp/L).
 \tag{7}
$$
For $0<\xi<1$ we have
$$
 \log\frac{|F(\xi)|}{1+\xi z}
 \ge (p-1)\log(1-\xi/t)
      +\frac{\xi^2}2\sum_{i>1}\log(1+y_i^2).
 \tag{8}
$$
The Perron factor dominates $1+\xi z$, and $|1+\xi\lambda_i|\ge(1-\xi/t)\sqrt{1+\xi^2y_i^2}$. Then use concavity of the logarithm.

For an upper bound take a threshold $R\ge2$ and $\xi=R^{-2}$. Define the degree of a vertex as the sum of its row and column sums in $N$. Call a vertex low if its degree is at most $R$, medium if the degree is in $(R,R^8]$, and high otherwise. Let $a_R$ be the sum of the medium degrees. Split
$$
 N=P+V+U
$$
by putting entries between low vertices in $P$, entries incident to a high vertex in $U$, and the rest in $V$. The operator norm of $P$ is at most $R$ by its maximum row and column sums. The squared Frobenius norm of $V$ is at most $a_R$, and $\operatorname{rank}U\le4e/R^8$ by counting high rows and columns.

The trace expansion for $\log\det(I+\xi P)$ converges since $\xi R<1$. Its linear term vanishes and the quadratic term is nonpositive. For $j\ge3$, $|\operatorname{tr} P^j|\le eR^{j-2}$ by Frobenius Cauchy-Schwarz and the operator norm bound. Thus
$$
 \log|\det(I+\xi P)|\le 2 e\xi^2/R .
$$
Now factor $I+\xi J/b$ out of $I+\xi A$. Its determinant is $1+\xi z$ and its inverse is $I-\alpha J/n$, where $\alpha=\xi z/(1+\xi z)$. Next factor $I+\xi P$, whose inverse $Y$ has operator norm at most 2. This yields
$$
 \frac{F(\xi)}{1+\xi z}=\det(I+\xi P)\det(I+S+T),
 \qquad S=\xi YV,\quad T=\xi Y(U-\alpha JN/n).
$$
Here $\operatorname{tr}S=0$ since $V$ has zero diagonal and no entries between low vertices, and $Y$ is the identity outside its low block. We have
$$
 \|S\|_F\le2\xi\sqrt{a_R},\quad
 \|T\|_F\le4\xi\sqrt e,\quad
 r=\operatorname{rank} T\le 1+4e/R^8 .
$$

For clarity, when $\operatorname{tr}S=0$ we use the inequality
$$
 \log|\det(I+S+T)|\le
 \tfrac12\|S\|_F^2+\sqrt r\,(2\|S\|_F+\|T\|_F).
$$
Make a unitary basis change so only the first $r$ rows of $T$ can be nonzero. In Hadamard's bound these first rows contribute at most the sum of their row norms in $S$ and $T$, by $\log(1+u)\le u$. The remaining rows contribute at most half their squared norms in $S$ plus the real parts of their diagonal entries in $S$, as in (5). The latter sum is bounded by $\sqrt r\|S\|_F$ by the zero trace. This proves the inequality.

Putting this together using $a_R\le2e$ gives
$$
 \frac1{p\xi^2}\log\frac{|F(\xi)|}{1+\xi z}
 \le O(K/R)+2a_R/p+O(R^2\sqrt{K/p}+K/R^2).
$$
Take thresholds starting at $L$ and repeatedly replace $R$ by $R^9$ while $R\le t^{1/32}$. There are $\Theta(L)$ choices because $\log R$ grows by a factor of 9 at each step. Their medium intervals are disjoint. For one choice $a_R=O(e/L)$. As $p>\sqrt t$, the right side is now $O(K/L)$. On dividing (8) by $p\xi^2$ the first term contributes at worst $-O(1/(t\xi))$, which is negligible since $\xi\ge t^{-1/16}$. This proves (7).

### Coefficient bounds and the arithmetic cancellation

Put
$$
 \eta=K/\sqrt L=o(1),\qquad Q=p(K+\log L).
$$
We have $\log(b+n)=O(\log t)=O(Q)$ by legality and (4). Also
$$
 \frac{Q}{\log t}=o\left(\frac{\eta p}{\log L}\right),\qquad
 \frac Q{\log t}\ \text{is bounded below by a positive constant}.
 \tag{9}
$$
Constants denoted $C$ in estimates may increase from line to line. We will use the following bounds for $0\le j\le p$.

* In the first case, $|\chi_j|\le t^{-j/12}$ for $j\ge\eta p$, and $|D_j|\le\exp(O(p\log L))$.
* In the second case,
$$
 |\chi_j|\le\left(\frac{C Kp}{Lj}\right)^{j/2}\quad (j\ge Kp/L),\qquad
 |D_j|\le\left(\frac{C Kp}{j}\right)^{j/2}\quad (j\ge1).
 \tag{10}
$$
* In both cases $|\chi_j|\le\exp(O(p))$.

To prove these claims, for any $R\ge1$ we have
$$
 \max_{|X|=R}|\chi(X)|\le
 \frac{1+R\rho}{1+z}
 \exp\!\left(R\sum_{i>1}|\lambda_i|\right).
$$
The prefactor is at most $R(1+B)$. In the first case use (6) with $R=t^{1/10}$ and Cauchy's bound. The extra logarithmic cost $O(\log t)+pt^{-1/10}$ is $o(j\log t)$ when $j\ge\eta p$, by (9). Taking $R=1$ also gives the last claim.

In the second case, use conjugate pairs. The product of $1+(x+\mathrm i y)X$ and $1+(x-\mathrm i y)X$ has modulus at most $(1+R|x|)^2(1+R^2 y^2)$ on this circle. Real roots have the corresponding linear bound. Since $\log(1+R^2u)\le R^2\log(1+u)$ for $u\ge0$, (1) and (7) give
$$
 \max_{|X|=R}|\chi(X)|\le 2R\exp\big(2Rp/t+O(R^2 Kp/L)\big).
$$
Use $R=\sqrt{Lj/(Kp)}$ for (10) and $R=1$ for the last claim.

Whenever $z\ge\rho/2$, (5) for $D$ on $|X|=\sqrt{j/(Kp)}$ gives the bound on $D_j$ in (10), also sufficient in the first case. If $z<\rho/2$, use $0\le\operatorname{tr} N^j\le\operatorname{tr} A^j\le p\rho^j$ for $j\ge1$ and $\rho\le2B$. The formal identity
$$
 D(X)=\exp\!\left(\sum_{j\ge1}(-1)^{j-1}\operatorname{tr}(N^j) X^j/j\right)
$$
bounds $|D_j|$ by the coefficient of $X^j$ in $(1-\rho X)^{-p}$, proving the remaining estimate.

The key integrality property from (3) is
$$
 (b+n)(D_h\chi_j-D_j\chi_h)=D_h E_j-D_j E_h\in\mathbb Z .
 \tag{11}
$$
The estimates above give
$$
 (b+n)|\chi_p|\max_{0\le j\le p}|D_j|=o(1).
 \tag{12}
$$
Indeed, in the second case $(C Kp/j)^{j/2}$ is increasing up to $j=p$ for $C$ large, and $(C K^2/L)^{p/2}$ dominates the product as an upper bound before multiplying by $b+n=O(t^2)$, with $p>\sqrt t$ and $K=o(\sqrt L)$. In the first case use (9) and $|\chi_p|\le t^{-p/12}$.

Since $\chi_p\ne0$ and $D_0=1$, integrality of $E_p$ now forces $D_p\ne0$. Define
$$
 \omega=\chi_p/D_p,\qquad
 D_{\le p}(X)=\sum_{j=0}^p D_jX^j,\qquad
 U(X)=\chi(X)-\omega D_{\le p}(X),\qquad \ell=\deg U.
$$
We have $1\le\ell<p$ because $D_1=0$, $\chi_1>0$. By (11) and (12),
$$
 |U_\ell|\ge\frac1{(b+n)|D_p|},\qquad
 |\chi_\ell|\ge\frac1{2(b+n)|D_p|}\ge\exp(-O(Q)).
 \tag{13}
$$
We will need the sharper degree estimate
$$
 \ell=O(\eta p).
 \tag{14}
$$
In the first case it follows at once by comparing (13) to $|\chi_\ell|\le t^{-\ell/12}$ if $\ell\ge\eta p$, and using (9). For the second case we give an argument that controls arithmetic cancellations even when $|D_p|$ is large.

### Positive coefficients under a shift

The following shift will serve in both spectral cases. Use $r=2/t$ and
$$
 S(X)=(1+rX)^p\chi\big(X/(1+rX)\big)
     =\frac1{1+z}\prod_{i=1}^{p}\big(1+(\lambda_i+r)X\big).
$$
Each linear factor from a real root and each quadratic from a conjugate pair has positive coefficients because $x_i>-1/t$. Also $|\lambda_i+r|\ge|\lambda_i|$, so $S_p\ge|\chi_p|$. We have
$$
 S_k=\sum_{j=0}^k\binom{p-j}{k-j}r^{k-j}\chi_j,\qquad
 \chi_k=\sum_{j=0}^k\binom{p-j}{k-j}(-r)^{k-j}S_j .
 \tag{15}
$$
The sums of absolute weights are at most $(1+2/t)^p\le\exp(2B)$. In particular $S_k\le\exp(O(Q))$ for all $k$.

Choose $d=0$ or $1$ with $S_d\ge1/2$, possible since $S_0=1/(1+z)$ and $S_1=(z+rp)/(1+z)$. For integers $d\le q\le i\le p$, there is a $k\in\{q,q+1\}$ with
$$
 S_k S_{i+d-k}\ge \frac{S_i S_d}{2p}.
 \tag{16}
$$
In the product of positive linear and quadratic factors consider one term of total degree $i$ and one of degree $d$. Swap their monomial choices one factor at a time. The degree starting at $d$ reaches $q$ or $q+1$ since each step changes it by at most 2 and it ends at $i$. Stop at the first such crossing. The product of the two contributions including the overall scalars is unchanged. Each resulting ordered pair has at most $p$ preimages. Indeed the original degree-$d$ term has at most $p$ choices as a list of monomial degrees, and then the degree-$i$ choices follow by the per-factor sums. Summing and choosing the larger of the two coefficient products gives (16).

### Proof of the sharper degree estimate

In the second case assume, passing to a subsequence, that $\ell/(\eta p)\to\infty$. By (13) and (15) there is an $i\le\ell$ with
$$
 S_i\ge\tfrac12\exp(-2B)|\chi_\ell|\ge\exp(-O(Q)),\qquad
 \ell-i=O(Q/\log t).
 \tag{17}
$$
Indeed in the inverse formula the terms with $\ell-j>H$ have total magnitude at most $3^p\exp(O(Q))t^{-H}$, negligible compared with $|\chi_\ell|/2$ for $H=\lceil C Q/\log t\rceil$ with sufficiently large constant $C$. Restricting to the other terms gives $S_i\ge \frac12\exp(-2B)|\chi_\ell|$.

We next show that every nonzero $\chi_j$ with $2\ell/5\le j\le\ell$ satisfies
$$
 D_j\ne0,\qquad \frac{\chi_j}{D_j}=\frac{\chi_\ell}{D_\ell}.
 \tag{18}
$$
For each integer $q$ from $\lceil i/3\rceil$ to $i$, (16) and (17) give $S_k\ge\exp(-O(Q))$ at $k=q$ or $q+1$, using the upper bound on the other coefficient. The forward formula in (15) then gives a nonzero $\chi_j$ with $q-H\le j\le q+1$. Indeed the contribution with $k-j>H$ has the same negligible bound as in (17). Here and below we enlarge the fixed constant in $H$ if needed, after fixing the exponential lower bounds. Thus successive nonzero indices between $2\ell/5$ and $\ell$ differ by at most $2H+3$, using $\ell-i\le H$ and $H=o(\ell/\log L)$ by (9).

For any two such indices $h,j$ within $2H+3$ we have
$$
 |\chi_j D_h|\le
 \left(\frac{C Kp}{j\sqrt L}\right)^j\exp(O(H\log L)) .
$$
This follows from (10) since the logarithm of the bound for $D_h$ varies by $O(\log L)$ per index in this range. The base tends to zero by the assumption on $\ell$, and $\log t=o(j)$ since $p>\sqrt t$. Thus both terms in (11) after multiplication by $b+n$ tend to zero, forcing that integer to vanish. Moreover $(b+n)|\chi_j|<1$ by (10), so $D_j=0$ would imply $\chi_j=0$. This proves (18) along the chain of nonzero indices.

Now take $q=\lfloor(i+d)/2\rfloor$ in (16). Choosing the larger coefficient in the product gives some $k$ with $|k-i/2|\le2$ and
$$
 S_k\ge\exp(-o(\ell))\sqrt{|\chi_\ell|},
$$
since $\log p+B=o(\ell)$. In the forward expansion (15), the terms with $k-j>H$ are negligible compared with this lower bound. All remaining indices have $2\ell/5\le j\le\ell/2+2$, so (18) and (10) bound the rest in magnitude by
$$
 \exp(2B)|\chi_\ell|\left(\frac{C Kp}{\ell}\right)^{\ell/4+1}
$$
using $|D_\ell|\ge1$. After dividing by $\sqrt{|\chi_\ell|}$ and applying (10) to $\chi_\ell$, this implies
$$
 1\le \exp(o(\ell))
 \left(\frac{C Kp}{\ell\sqrt L}\right)^{\ell/2},
$$
a contradiction. This completes (14).

### A remainder estimate at the stability scale

We next show
$$
 |\omega|\le\exp(O(Q))\,t^{-p+\ell}.
 \tag{19}
$$
By (15), for $k>\ell$,
$$
 S_k\le\exp(O(Q))\,t^{\ell-k}
       +\exp(2B)|\omega|\max_{j\le k}|D_j|.
 \tag{20}
$$
This bounds the terms through $\ell$ using $|\chi_j|\le\exp(O(p))$ and the remaining terms using $\chi_j=\omega D_j$.

First take $i=p$ and $q=\lfloor(p+d)/2\rfloor$ in (16). For some $|k-p/2|\le2$ we obtain $S_k\ge\sqrt{|\chi_p|/(4p)}$. As $\ell=o(p)$, (20) applies. Its second term is negligible against this lower bound. Indeed $|\omega|\le|\chi_p|$. In the first case use $|\chi_p|\le t^{-p/12}$ and $\max_{j\le p}|D_j|\le\exp(O(p\log L))$. In the second case use $\max_{j\le k}|D_j|\le(CK)^{p/4+1}$ by (10). The resulting ratio is at most $\exp(o(p))(C K^2/L)^{p/4}=o(1)$. Squaring gives
$$
 |\omega|\le|\chi_p|\le\exp(O(Q))\,t^{-p+2\ell}
$$
using (4) to absorb fixed powers of $t$.

Now (13) and the inverse formula of (15) give an $i\le\ell$ with
$$
 S_i\ge\exp(-O(Q))\,t^{\ell-i},
$$
since the sum of the weights after extracting $t^{-(\ell-j)}$ in each is at most $3^p$. For some $|2k-i-p|\le2$ we have
$$
 S_k\ge3^{-p/2}\sqrt{S_i S_p}.
$$
Choose a single term contributing at least $3^{-p}S_i$ to degree $i$. Pair it with the unique term of degree $p$. For each factor, assign its two monomials to two new products, the larger degree going to the product of smaller current degree. The total degrees differ by at most 2 throughout. The product of contributions is unchanged, so take the larger contribution.

For this $k>\ell$, applying (20) gives
$$
 \exp(-O(Q))\,t^{(\ell-i)/2}\sqrt{|\omega|}
 \le\exp(O(Q))\big(t^{\ell-k}+|\omega|\big).
$$
The preliminary bound $|\omega|\le\exp(O(Q))t^{-p+2\ell}$ absorbs the second term into the left since $\ell=o(p)$ and $Q=o(p\log t)$. Squaring yields $|\omega|\le\exp(O(Q))t^{-2k+\ell+i}$, proving (19).

### Recovering the trace on a small circle

Reverse the polynomials with a sign change,
$$
 f(w)=w^p\chi(-1/w),\qquad u(w)=w^pU(-1/w)=w^{p-\ell}g(w).
$$
The roots of $f$ are precisely the $\lambda_i$. The polynomial $g$ has degree at most $\ell$ with $|g(0)|=|U_\ell|\ge\exp(-O(Q))$. Its modulus on the unit disk is at most $\exp(O(Q))$. By (19), uniformly on $|w|\le1$,
$$
 |f(w)-u(w)|\le\exp(O(Q))\,t^{-p+\ell}.
 \tag{21}
$$
Choose $A_0=\exp(C Q/p)$ with a sufficiently large fixed constant $C$. Notice $A_0=(\log t)^{o(1)}$ since $Q/p=K+\log L=o(L)$. There is some $a\in[A_0/t,2A_0/t]$ on which
$$
 |g(w)|\ge |g(0)|\exp(-4\ell)\qquad (|w|=a).
$$
Indeed factor $g(w)/g(0)$ as a product of $1-w/\xi$ over its roots. Each magnitude on the circle is at least $|1-a/|\xi||$. Write $a=vA_0/t$, $s'=|\xi|t/A_0$. The integral over $1\le v\le2$ of the negative part of $\log|1-v/s'|$ is at most 4. For $s'<1/2$ it is zero. For $s'>4$ it is at most $\log 2$. Otherwise use $\log 4$ plus the integral of the negative part of $\log|v-s'|$, at most 2. Sum over the roots and choose $v$ with at most this average.

Thus $|u(w)|\ge(A_0/t)^{p-\ell}\exp(-O(Q))$ on this circle, with implicit constant independent of $C$. Since $\ell=o(p)$, (21) gives $|f/u-1|<1/2$ there for the indicated large choice of $C$. Rouché's theorem gives at least $p-\ell$ roots of $f$ inside. The number of nonzero roots of $u$ inside is only $O(Q/\log t)$. Indeed by Jensen's formula each such root of $g$ contributes at least $\log(1/a)\sim\log t$ to the difference between the mean of $\log|g|$ on the unit circle and $\log|g(0)|$, at most $O(Q)$.

By the argument principle and integration by parts, the difference between sums of inner roots of $f$ and $u$ is
$$
 \frac{1}{2\pi\mathrm i}\oint_{|w|=a} w(f'/f-u'/u)\,dw
 =-\frac{1}{2\pi\mathrm i}\oint_{|w|=a}\log(f/u)\,dw .
$$
The single-valued logarithm near the circle has modulus at most $\log 2$ by its power series about 1. The difference of sums has modulus at most $a$. Thus the sum of the inner roots of $f$ has modulus at most
$$
 a\big(1+O(Q/\log t)\big)=o(\eta p/t),
$$
since $(K+\log L) A_0/(\eta\log t)\to0$ and (9) holds.

The Perron root is outside since $\rho>1$. Among the at most $\ell$ outer roots of $f$, each other than the Perron root has real part above $-1/t$. Taking real parts in the trace and using (14) gives
$$
 \gamma=\rho-z\le o(\eta p/t)+\ell/t=O(Kp/(t\sqrt L)).
$$
This contradicts (2) since $B=o(\sqrt L)$, proving Theorem 1.

## Proof of Theorem 2

We now give the construction, using fresh local matrix names. The path idea follows [#2549, woud420-20](https://github.com/woud420/left-to-solve-biology/tree/35ebced287a40f110a4f90611c74c5a9cfbafd75/evidence/ctln-target-free-clique-smallest-counterexample/woud420-20). The new ingredients are a smaller grid built from a Hamiltonian path decomposition, a column-balancing rule, and a different signed path matrix with a complex boundary term.

Suppose the missing-arc matrix $N$ has constant row sum $d>0$. The uniform vector
$$
 x^*=\frac{s+1}{1+td+sn}\mathbf1
$$
is strictly positive and solves $(I-W)x^*=\mathbf1$ at drive 1. For any positive drive multiply this vector by the drive. There are no off-support inequalities and the missing arcs give a nonclique. The matrix $\mathcal K=(I-W)/\varepsilon=I+tN+sJ$ acts by $1+td+sn$ on the uniform line, with $sJ$ vanishing on the quotient. Thus stability reduces to the remaining spectrum of $N$.

### The grid

Take an integer $m\ge2$. Label sites by $(j,v)$ with $0\le j<m$ and $v\in\mathbb Z/(2m)$. Use the Walecki paths
$$
 W_j=(j,j-1,j+1,\ldots,j-(m-1),j+(m-1),j-m).
$$
Every unordered pair of distinct labels appears consecutively exactly once among these paths. Indeed edge sums alternate between $2j-1$ and $2j$ modulo $2m$, accounting respectively for all $m$ pairs of the odd sum and all $m-1$ unequal pairs of the even sum. Every label is an endpoint once.

For each $(j,v)$ take $B_{j,v}$ to be the two neighbors of $v$ along $W_j$, replacing the missing neighbor at an endpoint by $v$ itself. For fixed $v$ the sets $B_{j,v}$ partition all labels as $j$ varies. Put
$$
 T_{(j,v),(\ell,w)}=\mathbf1_{\{w\in B_{j,v}\}}.
$$
Every row and column sums to $2m$ since each label appears twice as a neighbor on each path, counting the endpoint convention. Also $T^2=2J$. Indeed for each of the two choices of intermediate label, the intermediate path index is uniquely determined by the final label. Thus $2m$ is the only nonzero eigenvalue and it is simple, by taking the quotient by the uniform line.

Split each path into two lists of sites pointing from the endpoints inward. This gives $2m$ disjoint lists of length $m$. Consecutive sites on each list are linked in both directions by $T$. The diagonal ones of $T$ occur exactly at list starts. Each column of $T$ has exactly two start targets. One uses the endpoint itself, and the other uses the adjacent label, since the second and penultimate labels $j-1$ and $j+m-1$ across the paths also cover all labels once.

### The signed matrix and the balanced graph

A group $u$ consists of a site and a bit. Use
$$
 T_2=T\otimes J_2,\quad
 H=\begin{pmatrix}1&1\\1&-1\end{pmatrix},\quad
 W_4=H\otimes H,\quad
 R=\begin{pmatrix}-1&1\\-1&-1\end{pmatrix},\quad
 B_4=I_2\otimes R,
$$
where $J_2$ is all ones. Thus $W_4^2=4I_4$. Refine each group by a bit $r$. On these refined indices define a signed matrix $L$ using four-by-four site blocks. For each list $a_0,\ldots,a_{m-1}$ put $B_4$ at $(a_0,a_0)$, $W_4$ at $(a_i,a_{i+1})$, and $-W_4$ at $(a_{i+1},a_i)$. Set all other blocks to zero.

The two-by-two blocks of $L$ indexed by group pairs $(u,c)$ are either entirely signed ones or entirely zero. Every nonzero block lies on the support of $T_2$. Call such a block used. Call a zero block on that support free. For each source group $c$ there are $4m$ supported targets. Of these, the number used is 3 at starts, 4 at interior sites, and 2 at last sites. At each start source reserve one free nonstart target and mark it with a star. This is possible because among the $2m-2$ nonstart target sites at most one is used. The remaining free targets now have even count in each column. Mark half with 0 and half with 1. For definiteness take the first available star in index order and alternate 0 and 1 in index order on the rest.

Finally the $16m^2$ vertices are $(u,r,\sigma)$ with $\sigma$ one more bit. For target $(u,r,\sigma)$ and source $(c,l,\tau)$, set $N$ to 1 exactly under the following rules.

| Group pair | Condition for a missing arc |
|---|---|
| Used | $(-1)^{\sigma+\tau}=L_{(u,r),(c,l)}$ |
| Free, marked 0 or 1 | $l$ equals the mark |
| Free, starred | $l=r$ |
| Outside the support of $T_2$ | Never |

The graph has every arc between distinct vertices except the indicated missing arcs. Diagonal entries of $N$ vanish, since a supported diagonal block uses $R$ with diagonal entries $-1$. Each supported block gives two entries per target row, so $d=8m$. Each used or starred block also contributes two entries per column. A pair of free blocks marked 0 and 1 contributes four in total, proving constant column sum $d$.

For larger orders append zero columns and copy the first row into every new row. This preserves row sums and the zero diagonal. The block triangular form appends only zero eigenvalues to $N$.

### Reduction to the path factors

On the core split into vectors constant in $\sigma$ and vectors proportional to $(-1)^\sigma$. Both spaces are invariant.

* On the constant space write $S$ for the induced matrix. On vectors constant also in $r$, $S$ acts by $2T_2$, with sole nonzero eigenvalue $8m$ simple. The quotient is represented by the difference between the two values of $r$ in each group. Only starred blocks contribute, giving twice the source difference. This quotient has square zero, since its nonzero entries go from start columns to nonstart rows.
* On the alternating space the used blocks give exactly $L$ and free blocks cancel.

On a list change basis by $I_4$ at even positions starting at 0 and by $W_4$ at odd positions. The first diagonal block stays $B_4$. Each off-diagonal block is now scalar, with right coefficient $4$ at even positions and $1$ at odd positions and left coefficient the negative of that row's right coefficient. Each neighboring pair has product $-4$. Diagonalizing $B_4$ gives boundary entries $-1\pm\mathrm i$, each twice.

Put $x=(1+\lambda)/t$ and
$$
 F_0=1,\quad F_1=x,\quad F_j=xF_{j-1}+4F_{j-2}.
$$
The zero-diagonal tridiagonal path with $xI$ added has determinant $F_m$. Subtracting $1\pm\mathrm i$ in the first diagonal position subtracts $(1\pm\mathrm i)F_{m-1}$ from that determinant. Therefore, defining
$$
 P_m(\lambda)=t^{2m}\big[(F_m-F_{m-1})^2+F_{m-1}^2\big],
$$
we get
$$
 \det(\lambda I+\mathcal K)
 =(\lambda+1+td+sn)(\lambda+1)^{n-1-8m^2} P_m(\lambda)^{4m}.
$$
The exponent $4m$ counts two copies on each of $2m$ lists.

### Uniform stability

Suppose $P_m(\lambda)=0$ with $\Re\lambda\ge0$, hence $\Re x\ge1/t$. Write
$$
 x=2(w-w^{-1}),\qquad w=\exp(a+\mathrm i\theta),\quad a>0,\quad c=\cos\theta>0 .
$$
The two possible $w$ have product $-1$ and neither has modulus 1 since $\Re x>0$. We have
$$
 F_j=2^j\frac{w^{j+1}-(-1/w)^{j+1}}{w+1/w}.
$$
For some $\beta=1+\mathrm i\sigma$ with $\sigma=\pm1$, $F_m-\beta F_{m-1}=0$. Substitution gives
$$
 \exp((2m+1)a)=\frac{|1+\beta w/2|}{|w-\beta/2|}.
$$
Set $v=\sigma\sin\theta$, $r=\exp a$. Squaring numerator and denominator and dividing each by $r$ gives
$$
 A=r^{-1}+r/2+c-v,\qquad D=r+(2r)^{-1}-c-v.
$$
Thus
$$
 0<q=\tanh((2m+1)a)=\frac{A-D}{A+D}
 \le\frac{2c}{3-2v}\le\frac2{\sqrt5},
$$
where $(3-2v)^2-5(1-v^2)=(3v-2)^2$. The power series makes $\operatorname{atanh}(q)/q$ increasing for $0<q<1$, and
$$
 \operatorname{atanh}(2/\sqrt5)=\operatorname{arcosh}\sqrt5<13/(4\sqrt5).
$$
Indeed the first three terms of $\cosh(13/(4\sqrt5))$ sum to $1+169/160+(169/80)^2/24>\sqrt5$. Therefore $(2m+1)a\le(13/8)q<2$. The series for $\sinh a$ has successive ratios at most $a^2/6<1/(2m+1)$, so $\sinh a<(2m+1)a/(2m)$. It follows that
$$
 \Re x=4c\sinh a
 < \frac{13}{4m}\frac{2(1-v^2)}{3-2v}
 \le \frac{13(3-\sqrt5)}{4m}
 < \frac{5}{2m}.
$$
The middle inequality follows by completing the square,
$$
 (3-\sqrt5)(3-2v)-2(1-v^2)=2\left(v-\frac{3-\sqrt5}{2}\right)^2,
$$
and the last uses $29^2<5\cdot13^2$. For $m\ge5t/2$ this contradicts $\Re x\ge1/t$. Hence the Jacobian $-\varepsilon\mathcal K$ is strictly stable, proving Theorem 2.

## Proof of Theorem 3

We use the auxiliary-polynomial method for the trace problem of totally positive algebraic integers. Here the numbers of interest come from eigenvalues near the imaginary axis, and the characteristic polynomial can have a growing denominator. We give the polynomial certificate and all estimates needed for this setting.

### A scalar inequality and its certificate

For each pair $(w,f)$ of positive integer weight and monic integer polynomial from `AUX` in the program set $c_f=w/10^6$. Coefficients are listed in descending order. The exact auxiliary inequality is
$$
 H(Y)=Y-\sum_f c_f \log |f(Y)|\ \ge\ \frac{57}{32}\qquad(Y\ge0).
 \tag{22}
$$
At a zero of any $f$ take $H=+\infty$. The choices were found by searching low-degree polynomials and numerically optimizing weights. Only the following exact certificate is needed.

The function tends to $+\infty$ at infinity and at all poles of its derivative, including zero because $f(Y)=Y$ occurs. Every finite minimum is therefore at a zero of
$$
 10^6\prod_f f-\sum_f w f'\!\prod_{g\ne f}g.
$$
The program constructs this polynomial over the integers. Its degree is 183. For each integer $u$ in `CRITICAL` it checks a strict sign change on $[u,u+3]/10^{10}$ by evaluating at both endpoints and clearing denominators. It checks that all 183 intervals are positive and disjoint, accounting for every root.

On each such interval the program lower bounds $Y$ by the left endpoint and upper bounds $|f(Y)|$ by interval Horner evaluation. Logarithms are bounded by integer arithmetic. For $1\le a/b\le2$, put $r=(a-b)/(a+b)$. The series for $\log(a/b)$ has terms $2r^j/j$ for positive odd $j$. The program multiplies the first 12 terms by $10^{12}$ and rounds each down to an integer. The omitted tail before scaling is at most
$$
 \frac{2(1/3)^{25}}{25(1-1/9)}<10^{-12}.
$$
Thus adding 13 to the sum of floors gives a rigorous scaled upper bound. General positive arguments are reduced to this range by a power of two, using the upper bound on $\log 2$ for a positive exponent and the lower bound for a negative exponent. The resulting lower bound across the intervals is
$$
 \frac{356251801137386221}{200000000000000000}>\frac{57}{32}.
$$
This proves (22). No root-finding or floating-point logarithm is required for replay.

We need the perturbation consequence
$$
 y^2-\sum_f c_f\log|f(-(x+\mathrm i y)^2)|\ge\frac{57}{32}-o(1)
 \qquad(|x|\le t^{-1/4},\ y\in\mathbb R).
 \tag{23}
$$
This is uniform. For $|x|\le1$ the left side tends to infinity uniformly as $|y|\to\infty$ by polynomial growth. If the bound failed by a fixed amount, pass to a subsequence with $y$ converging and $x\to0$. At a zero of an auxiliary polynomial the left side tends to infinity, and elsewhere the limit obeys (22).

### Reduction and size of the nonzero spectrum

It suffices to consider sequences with $n=O(t^2)$. Use $M=N$ in the uniform-activity case and $M=A=N+J/b$ in the rational case. Write $\lambda_i=x_i+\mathrm i y_i$ for the $p$ nonzero eigenvalues of $M$, including multiplicities, with Perron root $\rho=\lambda_1$. Write $z=\operatorname{tr} M$, which is zero in the first case and $n/b$ in the second. Use $u=1$ in the first case. Then $u\det(XI-M)$ has integer coefficients, by rank-one expansion in the rational case. Consequently
$$
 \prod_{i=1}^p|\lambda_i|\ge1/u.
 \tag{24}
$$

In the first case uniform activity forces constant positive row sum $d$ in $N$, so $\rho=d\ge1$ and $x_i>-1/t$ for $i>1$ by the uniform-line quotient. In the second case use the reduction and cycle argument of Theorem 1. In both cases $\rho\ge1$, $0<\rho-z\le p/t$, $\sum_{i>1}|x_i|\le2p/t$ and $\operatorname{tr}(M^2)\ge z^2$. Thus $p\ge2$, and
$$
 \sum_{i>1}|\lambda_i|^2
 \le \rho^2-z^2+2\sum_{i>1} x_i^2
 \le 2zp/t+9p^2/t^2 .
$$
By (24) and the arithmetic-geometric mean inequality,
$$
 (u\rho)^{-2/(p-1)}
 \le O(z/t+p/t^2).
 \tag{25}
$$

We claim $p\to\infty$. This follows immediately from $z=0$ and $\rho\ge1$ in the first case. In the second let $\alpha=1/(2C+3)$, so $z=O(t^\alpha)$. If $p$ is bounded, pass to a subsequence on which it is fixed. Then $\rho=O(t^\alpha)$, and comparison of powers of $t$ in (25) gives
$$
 p\le1+\frac{2(C+\alpha)}{1-\alpha},\qquad \alpha p<1.
$$
For the last inequality use $\alpha(2C+2+\alpha)<1$.

Let $g\ge2$ be the length of a shortest directed cycle in the missing graph. We have $g\le p+1$. Indeed the polynomial $D$ from (3) has $D_j=0$ for $1\le j<g$ by expansion into directed cycle covers of principal submatrices. Since $E(X)=XD(X)\mathbf1^T(I+XN)^{-1}\mathbf1$ as a formal series,
$$
 E_{g-1}=(-1)^{g-2}\mathbf1^TN^{g-2}\mathbf1\ne0,
$$
and $F_{g-1}\ne0$ by (3). Now $\sum_{i>1}|\lambda_i|^2=o(1)$ by the estimate before (25), so $\operatorname{tr}(M^g)=\rho^g+o(1)$. Also $\rho^g-z^g=O(t^{\alpha(g-1)-1})=o(1)$ since $g-1\le p$. This contradicts $\operatorname{tr}(M^g)\ge z^g+\operatorname{tr}(N^g)\ge z^g+1$ from nonnegativity and the cycle. This proves the claim.

Since $u\rho$ is at most polynomial in $t$, the left side of (25) is now $t^{-o(1)}$. The right side would be $O(t^{-1/2})$ if $p\le t^{3/2}$. Therefore $p>t^{3/2}$ eventually and the left side tends to 1. Equation (25) yields $p=\Omega(t^2)$. Further,
$$
 \sum_i |x_i|\le z+2p/t=O(t),\qquad
 \sum_i y_i^2\le\sum_i x_i^2=O(t^2),\qquad
 \sum_i x_i^2\ge\tfrac12 p\,u^{-2/p}=\Omega(t^2).
 \tag{26}
$$
Indeed $\operatorname{tr}(M^2)\ge0$ gives the middle relation, and (24) gives the last one by the arithmetic-geometric mean inequality.

### Isolating the high-degree factors

Factor the integer polynomial $u\det(XI-M)$ after removing powers of $X$ into primitive irreducibles over the integers with positive leading coefficients, and a positive integer content. Count each factor with multiplicity. The product of the leading coefficients is at most $u$. Let $q$ count roots, with multiplicity, in factors of degree at least $\sqrt t$. We show
$$
 \sum_i x_i^2\le(q/t)^2+o(t^2).
 \tag{27}
$$
Small factors with leading coefficient above 1 number at most $\log_2 u=O(\log t)$. Their total negative real parts in absolute value are at most $O((\log t)/\sqrt t)$. In each small monic factor the sum of the roots is an integer $m$. Since negative real parts in this factor total less than $1/\sqrt t$ in absolute value, $m\ge0$. The factors with $m\ge1$ number $O(t)$ by (26), as each contributes at least 1 to the positive parts. Their total negative mass is $O(\sqrt t)$. For a small monic factor with $m=0$ each real part has magnitude at most $1/\sqrt t$, so all such factors together contribute only $o(t^2)$ to the sum of real squares, by (26).

Remove these last zero-trace factors. The remaining trace is still $z=o(t)$. The remaining negative mass is at most $q/t+o(t)$ and hence so is the positive mass. The sum of positive squares is at most the square of this last bound. The negative squares total at most $p/t^2=O(1)$. This proves (27), and (26) then forces $q=\Omega(t^2)$.

For each high-degree factor $P$ of leading coefficient $a$ and each fixed auxiliary $f$, the resultant of $P$ and $f(-X^2)$ is a nonzero integer for large $t$. Indeed $P$ is irreducible of degree greater than $2\deg f$. By the resultant product formula,
$$
 \sum_{P(\lambda)=0}\log|f(-\lambda^2)|\ge-2(\deg f)\log a .
$$
Summed over high-degree factors, this lower bound is at least $-2(\deg f)\log u$. Discard roots with $|x_i|>t^{-1/4}$. There are only $O(t^{5/4})$ of them by (26), and each discarded logarithm is bounded above by $O(\log t)$ since $|\lambda_i|=O(t)$. Therefore for each $f$ the retained logarithms sum to at least $-o(t^2)$. Applying (23) and summing gives
$$
 (57/32)\,q-o(t^2)\le\sum_i y_i^2
 \le\sum_i x_i^2\le(q/t)^2+o(t^2).
$$
Dividing by $q=\Omega(t^2)$ proves $n\ge q\ge(57/32-o(1))t^2$, completing Theorem 3.

## Exact standard-parameter replay

Run `python3 -I run.py` on Python 3.12 with assertions enabled and NumPy available. The checker instantiates the following cases, all at $s=t=3$.

| $m$ | Vertices | Missing per row | Uniform activity | Constant column sum |
|---|---:|---:|---|---|
| 6 | 576 | 48 | $4/1873$ | Yes |
| 8 | 1024 | 64 | $4/3265$ | Yes |
| 8 | 1025 | 64 | $1/817$ | No |

The middle case is at the sufficient order from Theorem 2. The first is below that bound and uses the exact factor test directly. The last tests padding. The checker reconstructs $N$, checks degrees and fixed-point equations, and verifies the invariant spaces and basis changes on the actual matrices. It independently computes the path polynomial by Newton identities from traces of powers, checking agreement with the recurrence after accounting for multiplicities. For each distinct factor the leading Hurwitz determinants are checked positive by fraction-free Bareiss elimination. By the Routh-Hurwitz criterion all roots of every factor lie strictly in the left half-plane. The full product is expanded by its logarithmic derivative and cross-checked by evaluation at five integers.

For these checks the grid has at most 128 sites, so the grid square fits signed 16-bit integers. The signed 8-bit basis products have at most four nonzero summands of magnitude at most 4 per entry. Degree sums use at least 64 bits. Polynomial and trace arithmetic uses unbounded Python integers, and rational checks use exact fractions. No floating-point eigenvalues or empirical stability tolerances enter the certificate. The asymptotic proof is analytic and is independent of this finite replay.
