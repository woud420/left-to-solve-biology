# Subquadratic stable CTLN noncliques and a matching range of orders

Use $t=1+\delta/\varepsilon$, $s=1/\varepsilon-1$, $b=t/s$, so legality means $t>2$, $0<b<t(t-2)$. Write $n_{\min}(t,b)$ for the minimum order of a stable counterexample to the target-free clique conjecture.

**Theorem 1.** Take any integer $j\ge2$ with $8j^2\ge5t$. For every integer
$$
 n\ge 1+96j^2+4j+32j(j+1)(8j+b)
 \tag{1}
$$
there is a loopless digraph of order $n$ with a strictly stable full-support nonclique equilibrium at these weights. For fixed $n,j$, one graph works simultaneously for every legal pair satisfying these inequalities. In particular, taking $j=\lceil\sqrt{5t/8}\rceil$,
$$
 n_{\min}(t,b)\le(40\sqrt{10}+o(1))\,t^{3/2}+(20+o(1))\,bt .
 \tag{2}
$$
The errors in the two coefficients are uniform in $b$. Thus a quadratic lower bound at every legal pair is **false**, even with $b=1$. The construction is subquadratic for every $b=o(t)$.

**Theorem 2.** Fix $C\ge2$ and $0<\eta<1$. For rational $b=u/v$ in lowest terms with $u\le t^C$ and $1\le b\le t^{1-\eta}$,
$$
 n_{\min}(t,b)\ge (1/2-o(1))\,bt .
$$
Consequently the order is $\Theta(bt)$ in the range $\sqrt t\le b\le t^{1-\eta}$ under this arithmetic hypothesis. This includes all integers $b$ in that range. For example integer $b=\lceil\sqrt t\rceil$ gives growth of order $t^{3/2}$. We do not claim the sharp constant or a matching lower bound at fixed $b$.

The interval $[1,1]$ certifies part (b), existence at the standard parameters $(\varepsilon,\delta)=(1/4,1/2)$. Smaller standard examples were already known, including [PR #54](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/54) and [PR #138](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/138). This work concerns the dependence on the weights. It makes no claim of a new standard minimum or a resolution of the five-vertex question.

## Relation to previous bounds

The all-real upper bound $(2+o(1))t^2$ in [#2616, woud420-22](https://github.com/woud420/left-to-solve-biology/tree/7596f7f3f1ac7b80132ece49919d61ddc734c0eb/evidence/ctln-target-free-clique-smallest-counterexample/woud420-22) uses uniform activities. For uniform activities the order must be at least $(57/32-o(1))t^2$ by [#2605, woud420-21](https://github.com/woud420/left-to-solve-biology/tree/9bd9de1ae18544e06cb62618f5a319aa7dbeb16f/evidence/ctln-target-free-clique-smallest-counterexample/woud420-21), which also gives this lower bound for some choices of $b$ without assuming uniformity. Thus the present construction separates the general and uniform-activity problems at the same weights. It leaves the worst-case order quadratic.

The earlier signed paths and products of binary matrices in woud420-22, woud420-21 and [#2549, woud420-20](https://github.com/woud420/left-to-solve-biology/tree/35ebced287a40f110a4f90611c74c5a9cfbafd75/evidence/ctln-target-free-clique-smallest-counterexample/woud420-20) motivate the path calculation below. The new graph has four classes with unequal equilibrium levels. One vertex takes input in the missing graph from an entire large class and feeds both the intermediate vertices and a class of sinks. This lets the all-ones term in the CTLN weights stabilize a four-dimensional system while its quotient realizes four long paths. The lower bound uses the rank-one and Perron estimates of [#2471, woud420-17](https://github.com/woud420/left-to-solve-biology/tree/c19ef4a3b7d428e4ab08d2cdabf434b42d682322/evidence/ctln-target-free-clique-smallest-counterexample/woud420-17) and woud420-21 together with a fourth-coefficient argument that rules out small nonzero spectral degree. We include both proofs.

## Proof of Theorem 1

Use $N_{ij}=1$ for a missing arc $j\to i$ between distinct vertices, zero otherwise. Thus $N$ is binary with zero diagonal. The CTLN graph contains exactly the other arcs between distinct vertices. With $J=\mathbf1\mathbf1^T$ we have
$$
 K=(I-W)/\varepsilon=I+tN+sJ.
$$
We seek $Kx=(1+s)\mathbf1$ with $x>0$ at drive 1 and all eigenvalues of $K$ in the open right half-plane. This gives full support with no off-support conditions and a strictly stable Jacobian $-\varepsilon K$.

### The graph

First allow integer parameters $\ell\ge2$, $q\ge2$, $c\ge1$ with $m=4\ell=qc$. Put
$$
 k=4q,\qquad d=kc=4m,\qquad M=2d,\qquad R=4(q+m).
$$
Use four classes, in order a single vertex $h$, a class $L$ of size $M$, a class $H$ of size $R$, and $S$ sinks of the missing graph, where $n=1+M+R+S$. All specifications of parents below concern the **missing** arcs, that is, row entries of $N$.

Class $L$ has a reference vertex 0, path sites $1,\ldots,m$, and $M-1-m$ further vertices. The paths are four consecutive lists of length $\ell$, with first sites forming the set $D$. The extra vertices have the same parents as the reference. Give $h$ all of $L$ as parents and give each sink only $h$.

* Each row of $L$ has four parents in $L$. Use the four vertices in $D$, replacing the target itself by vertex 0 if the target is in $D$.
* Split the path sites into $q$ blocks by their indices modulo $q$. Each has size $c$. In each of four copies create $q+m$ vertices of $H$. The first $q$ correspond to the unmodified blocks. For each site $i$ there is also a vertex for its block with $i$ replaced by 0. Each vertex of $H$ takes $h$ and the $c$ vertices of its indicated block as parents.
* Each row in $L$ also takes one parent from $H$ per block in each copy. Use the unmodified block except for the following replacements in a row at a path site $i$. In the first two copies request the replacement for $i$ and also the replacement for its predecessor if present. In the last two copies request the replacement for $i$ if $i\notin D$ and also the replacement for its successor if present. Neighbors here are on the same path. Two requests in one copy are always for distinct blocks since $q\ge2$.

All other entries of $N$ vanish. Thus there are no loops or duplicate parents. There are missing arcs, so the support is not a clique.

The subspace of vectors constant on each of the four classes is invariant under $N$ and $J$. Their restrictions are respectively
$$
 Q=\begin{pmatrix}
 0&M&0&0\\
 0&4&k&0\\
 1&c&0&0\\
 1&0&0&0
 \end{pmatrix},\qquad
 \mathbf1 a^T,\qquad a=(1,M,R,S)^T.
$$

### The quotient by these four dimensions

On the quotient, $J$ vanishes. Differences among sinks receive zero, and $h$ has no difference coordinate. For $L$ use differences relative to vertex 0. In $H$ take differences relative to any one vertex of $H$. The induced matrix of $N$ on the two remaining sets of differences is
$$
 \begin{pmatrix}A&U\\V&0\end{pmatrix}.
$$
Blocks act on differences because all original blocks have constant row sums. The same holds for products, so $UV$ can be read directly from counts of length-two walks $L\to H\to L$.

On the path coordinates $A$ is diagonal with entry $-1$ at starts, zero elsewhere. The product $UV$ consists of four copies of $-T$, with
$$
 T=\begin{pmatrix}
 2&2&&\\
 2&4&2&\\
 &\ddots&\ddots&\ddots\\
 &&2&4
 \end{pmatrix}_{\ell\times\ell}.
$$
In fact the reference row receives each site four times through $H$. Relative to that row each path site loses two copies of each path neighbor and four copies of itself, or two copies of itself at a start. Replacements by the reference disappear in difference coordinates. All extra coordinates in $L$ give zero rows and columns in $A$ and $UV$.

Write $D_0=\operatorname{diag}(1,0,\ldots,0)$ on one path. The determinant of $xI$ minus the two-block matrix is
$$
 x^{R-M}\det(x^2I-x A-UV)
$$
by eliminating the $H$ differences at $x\ne0$. Including the sinks, the characteristic polynomial of the entire quotient is therefore
$$
 x^{n-4-8\ell}P_\ell(x)^4,\qquad P_\ell(x)=\det(x^2I+xD_0+T).
 \tag{3}
$$
This identity is polynomial even if $R<M$.

### A uniform path estimate

For $\ell\ge8$, every root of $P_\ell$ has real part above $-5/(4\ell)$. To see this, let $P_\ell(-y)=0$ with $\Re y>0$. Write
$$
 y=\sqrt2(w-w^{-1}),\qquad w=\exp(u+\mathrm i\theta),\quad u>0,\quad\cos\theta>0 .
$$
The two possible $w$ have product $-1$ and neither has modulus 1. For the determinants with no first-diagonal change, the recurrence
$$
 F_0=1,\quad F_1=y^2+4,\quad F_i=(y^2+4)F_{i-1}-4F_{i-2}
$$
gives $F_i=2^i(w^{2i+2}-w^{-2i-2})/(w^2-w^{-2})$. Thus $P_\ell(-y)=F_\ell-(2+y)F_{\ell-1}=0$ implies
$$
 w^{4\ell}(w-1/\sqrt2)=-(w^{-1}+1/\sqrt2).
$$
Hence $\exp(4\ell u)\le 3+2\sqrt2$ by the triangle inequality. We have $\log(3+2\sqrt2)<441/250$ by summing the exponential series through degree 9 and using $\sqrt2<99/70$. Thus $u<1/16$ for $\ell\ge8$. The successive terms of $\sinh u$ have ratios at most $u^2/6$, giving
$$
 \ell\Re y\le 2\sqrt2\,\ell\sinh u
 <\frac{(99/70)(441/500)}{1-1/(6\cdot16^2)}<5/4.
$$
This proves the path estimate. In (1) we take $\ell=2j^2\ge5t/4$, so (3) gives strict stability on the quotient after forming $K$.

### Activities and stability on the four classes

Put $D_Q(X)=\det(I+XQ)=1+4X-dX^2+MkX^3$. Multiplying by $I+XQ$ verifies
$$
 (I+XQ)^{-1}\mathbf1=\frac{1}{D_Q(X)}
 \begin{pmatrix}
 1-(M-4)X+k(M-c)X^2\\
 1-kX+kX^2\\
 1-(c-3)X+(M-4)X^2\\
 1+3X+(M-4-d)X^2+dX^3
 \end{pmatrix}.
 \tag{4}
$$
At $X=t>2$, the denominator and each numerator are positive, using $M=2d=2kc$, $k\ge8$, $d\ge32$. Calling this vector $v$, the class values
$$
 x=\frac{(1+s)v}{1+s a^T v}
$$
solve the fixed point equations. They are unequal, as the rows of $Q$ have unequal sums.

We show the eigenvalues of $Q+\mathbf1 a^T/b$ have positive real parts. This is sufficient since the restriction of $K$ is the identity plus $t$ times this matrix. From (4) and rank-one expansion,
$$
 b\det(wI+Q+\mathbf1 a^T/b)= b w^4+(n+4b)w^3+A_2 w^2+A_3w+A_4,
$$
where
$$
\begin{aligned}
 A_2&=3S-(M-4)-Mk-R(c-3)-bd,\\
 A_3&=(d-4)S+k(M-c)+Mk+R(M-4)+bMk,\\
 A_4&=dS.
\end{aligned}
$$
Take $\ell=2j^2$, $q=j$, $c=8j$, so $k=4j$, $d=32j^2$, $M=2d$, $R=d+4j$. Put $v_0=S/d\ge(8j+b)(1+1/j)$ by (1). Then
$$
 A_2=3S-16jd-bd+12j+4,\qquad
 A_3=(d-4)S+2d^2+24jd-5d-16j+8jbd .
$$
In particular
$$
 1-4/d\le A_3/(dS)\le1+2/v_0+(24j+8jb)/(d v_0)\le1+1/(2j).
$$
With $B=n+4b$, we have $S\le B\le S+4d+4b$. The degree-four Routh-Hurwitz condition follows from
$$
 A_2>\frac{b A_3}{B}+\frac{B A_4}{A_3}.
 \tag{5}
$$
Indeed this ensures positive coefficients and both inequalities $BA_2>b A_3$ and $BA_2 A_3>b A_3^2+B^2 A_4$. To verify (5), the right side is at most
$$
 bd(1+1/(2j))+(S+4d+4b)(1+8/d),
$$
using $(1-4/d)^{-1}\le1+8/d$. Subtract this upper bound from $A_2$ and drop the positive $12j+4$. The result increases in $v_0$, and at $v_0=(8j+b)(1+1/j)$ equals
$$
 12d-64j-96+b(3d/(2j)-12-8/j-32/d)>0.
$$
Thus all four roots have negative real parts and stability follows. This proves (1), and expansion at $j=\lceil\sqrt{5t/8}\rceil$ gives (2).

## Proof of Theorem 2

A clique support in a CTLN has equal activities by subtraction of the fixed point equations. An outside vertex receiving every arc from that support would then have positive net input $\varepsilon$ times the common activity, which is impossible. Restricting a counterexample to its active support thus gives a full-support nonclique. Use $n$ for its active size and $N$ for the missing-arc matrix. For this proof set
$$
 H=N+J/b,\qquad z=n/b,\qquad W_j=\mathbf1^TN^j\mathbf1,\qquad e=W_1.
$$
All eigenvalues of $H$ have real part greater than $-1/t$ since $K=I+tH$. Dividing the equilibrium equation by a positive common right side gives $(I+tN)v=\mathbf1$ for $v>0$. A zero row of $N$ implies $v_i=1$, hence column $i$ must vanish too. Every nonisolated vertex therefore has a predecessor. There is a directed cycle, and extending walks backwards gives $W_{j+1}\ge W_j\ge1$ for $j\ge1$.

Write $\rho=\lambda_1,\ldots,\lambda_p$ for the nonzero eigenvalues of $H$, with multiplicities and the Perron root first. We have $\rho>\operatorname{spr}(N)\ge1$. Summing the Perron eigenvector equation solved using $(\rho I-N)^{-1}$ and taking the trace of $H$ gives
$$
 0<\frac{e}{b\rho}\le\gamma=\rho-z
 =\frac1b\sum_{j\ge1} W_j/\rho^j < (p-1)/t .
 \tag{6}
$$
We have $2\le p\le e+1$ by the rank bound. If $z\ge\rho/2$ then $e\le2n\gamma$, and otherwise $\gamma>1/2$. Hence $n>t/2$. The absolute real parts off the Perron root sum to at most $2p/t$.

### Excluding small spectral degree

We prove that $p=\Omega(t/\sqrt n)$ for all real legal parameters. Suppose on the contrary that along a sequence with $t\to\infty$ we have $p\sqrt n/t\to0$. Then $\gamma=o(1)$, $z\ge\rho/2$ eventually and $e\le2n\gamma=o(\sqrt n)$. The second trace gives
$$
 \operatorname{tr}N^2+\sum_{i>1}|\lambda_i|^2
 \le \rho^2-z^2-2e/b+8p^2/t^2.
$$
If $\rho\le2\sqrt e$, use $\rho^2-z^2\le4\sqrt e\,\gamma=o(1)$. Otherwise $W_j\le e^2(\sqrt e)^{j-2}$ for $j\ge2$, by the two degree vectors having Euclidean norm at most $e$ and the Frobenius norm $\|N\|_F=\sqrt e$. Thus
$$
 \rho^2-z^2-2e/b\le2\rho\gamma-2e/b\le4e^2/(b\rho)=o(1)
$$
by $b\rho\ge n$. It follows that $\operatorname{tr}N^2=0$ eventually, and the other eigenvalues have total squared modulus $o(1)$.

The third trace now gives
$$
 \operatorname{tr}N^3=\rho^3-z^3-3ze/b-3W_2/b+o(1).
$$
When $\rho\le2\sqrt e$, $\rho^3-z^3\le12e\gamma=o(1)$. Otherwise expand $z=\rho-\gamma$ and use $\gamma e/b\le\rho\gamma^2$ in (6), obtaining
$$
 \rho^3-z^3-3ze/b-3W_2/b
 \le\gamma^3+\frac3b\sum_{j\ge3}\frac{W_j}{\rho^{j-2}} .
$$
For $h\ge1$ the odd-numbered edges of a walk of length $2h+1$ specify it completely, so $W_{2h+1}\le e^{h+1}$. A walk of length $2h+2$ is specified by $h$ alternating edges covering the first $2h$ vertices and its final two consecutive edges, so $W_{2h+2}\le e^h W_2$. As $e/\rho^2<1/4$, the sum with its prefactor is
$$
 O\left(\frac{e^2}{b\rho}+\frac{e W_2}{b\rho^2}\right)
 =O(e^2/n+e\gamma)=o(1)
$$
by (6). Thus eventually there are no directed cycles of lengths two or three.

Write $F(X)=\det(I+XH)$ and $D(X)=\det(I+XN)$. The principal-minor expansion gives $D_2=D_3=0$, $D_4\le0$ in coefficient notation, since only directed four-cycles contribute at degree four. The formal identity
$$
 bF=D\left(b+X\sum_{j\ge0}(-X)^j W_j\right)
$$
now gives $bF_1=n$, $bF_2=-e$, $bF_3=W_2$, $bF_4\le-W_3$. In particular $p\ge4$. By stability the coefficient of $X^4$ in
$$
 b(1+X/t)^p F\left(\frac X{1+X/t}\right)
$$
is positive, pairing conjugates after the shift. Yet it is at most
$$
 -W_3+(p/t) W_2+n(p/t)^3+b(p/t)^4<0
$$
eventually since $W_3\ge W_2\ge1$, $p\sqrt n/t\to0$, $b<t^2$ and $n>t/2$. This proves the spectral degree bound.

### The product estimate

For the asserted range of rational $b=u/v$, it suffices to consider $n\le bt\le t^{2-\eta}$. Now $p=\Omega(t^{\eta/2})$. The polynomial $u\det(XI-H)$ has integer coefficients by the rank-one expansion. Its lowest nonzero coefficient has modulus at least 1, so $\prod_{i>1}|\lambda_i|\ge1/(u\rho)$. Here $u\rho$ is at most polynomial in $t$ by $u\le t^C$ and $\rho\le z+p/t$. Therefore the arithmetic-geometric mean and the second trace give
$$
 1-o(1)\le(u\rho)^{-2/(p-1)}
 \le\frac{1}{p-1}\sum_{i>1}|\lambda_i|^2
 \le\frac{2zp/t+9p^2/t^2}{p-1}
 \le 2n/(bt)+o(1).
$$
This proves Theorem 2.

## Exact replay

Run `python3 -I run.py` on Python 3.12 with assertions enabled. It uses the standard library and exact integer and fraction arithmetic.

| $t$ | $b$ | $\ell$ | $q$ | $c$ | $S$ | Total order | $(\varepsilon,\delta)$ |
|---|---|---|---|---|---|---|---|
| 3 | 1 | 3 | 2 | 6 | 600 | 753 | $(1/4,1/2)$ |
| 3 | 1 | 8 | 2 | 16 | 3264 | 3657 | $(1/4,1/2)$ |
| 12 | 4 | 18 | 3 | 24 | 10752 | 11629 | $(1/4,11/4)$ |

The first case uses direct factor tests below the sufficient size in Theorem 1. The other two use (1) at equality. The program constructs all missing-parent lists, checks the four class actions and verifies the products inducing (3) directly from these lists. It solves the four-dimensional fixed point system at drive 1 and checks all equations by substitution. For example the first graph has class activities $(6205,49,820,1702)/813601$. There are no off-support conditions.

The program checks the characteristic polynomial on the four classes by Newton's identities for the scaled matrix $bK$ and also verifies the displayed quartic before the identity shift by interpolation against direct determinants. On each path it forms $t^{2\ell}P_\ell(-(Y+1)/t)$ by recurrence and verifies it at $2\ell+1$ distinct integers against direct determinants. By (3), the remaining factor for $\det(YI+K)$ on the quotient is $(Y+1)^{n-4-8\ell}$. Each nontrivial factor passes the exact Routh-Hurwitz test, checking positivity of every leading Hurwitz determinant by fraction-free elimination. Positive rescaling of the four-dimensional matrix preserves the stability sign. Finally it checks the rational inequalities used in the path estimate and prints the certified interval.
