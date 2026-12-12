# A cubic order bound for CTLN counterexamples

Use $t=1+\delta/\varepsilon$, $s=1/\varepsilon-1$ and $b=t/s$. The legal range is $t>2$ and $0<b<t(t-2)$.

**Theorem.** For every legal pair of real weights and every integer
$$
 n\ge 9000\,\lceil8t\rceil^3
$$
there is a loopless digraph on $n$ vertices with a strictly stable full-support equilibrium that is a nonclique.

There is a matching obstruction for a range of spectral degrees. Write $N$ for the missing-arc matrix with sources in columns and $J_0$ for the all-ones matrix. Let $p$ count the nonzero eigenvalues of $N+J_0/b$ with algebraic multiplicity. Along sequences of integer $b\sim t^2$ with $t\to\infty$, **every** stable full-support nonclique with $\log t=o(p)$ and $p=o(t^2)$ satisfies
$$
 \liminf n/t^3\ge 1/2.
$$
The construction has $p=2\lceil8t\rceil+1$. Thus the cubic exponent is sharp in this range. A general lower bound of cubic order without a restriction on $p$ remains open here.

This builds on the quartic bound in [#2513, woud420-18](https://github.com/woud420/left-to-solve-biology/tree/f1e9eb37990e7182c2853d637d107e06633d1a8f/evidence/ctln-target-free-clique-smallest-counterexample/woud420-18), the spectral method in [#2471, woud420-17](https://github.com/woud420/left-to-solve-biology/tree/c19ef4a3b7d428e4ab08d2cdabf434b42d682322/evidence/ctln-target-free-clique-smallest-counterexample/woud420-17), and the earlier construction in [#2395, woud420-16](https://github.com/woud420/left-to-solve-biology/tree/5723164d36115a7aad8eba7fb97c6001aa541299/evidence/ctln-target-free-clique-smallest-counterexample/woud420-16). Other predecessors include [PR #281](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/281) and [PR #283](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/283). Here a tridiagonal recurrence keeps the frequencies bounded independently of $t$. Paired classes cancel unwanted terms. Rounding in the recurrence gives an integral graph at arbitrary real weights, with a uniform bound on the residual polynomial.

The certified interval $[1,1]$ answers part (b), existence at $(\varepsilon,\delta)=(1/4,1/2)$ and drive 1. The checker includes a 435-vertex example of the new graph rule at those weights, with a second determinant calculation on its 18 classes. Smaller standard examples already exist, including [PR #54](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/54). The analytic proofs below establish the size results independently of the finite tests.

## Polynomials and the order of construction

Put $m=\lceil8t\rceil$, $r=m-2$, $h=64$. For a variable $y$ let $P_{-1}=0$, $P_0=1$, and use
$$
 Q_i=P_i-hyP_{i-1},\qquad L_i=2hP_i+hQ_i,\qquad
 P_{i+1}=P_i+y L_i=(1+3hy)P_i-h^2 y^2P_{i-1}.
$$
Write $E=P_m$ and $F=P_{m-1}$. For $0\le i\le m-1$,
$$
 (P_i-1)/y=\sum_{j<i}L_j,\qquad
 (Q_i-1)/y=\sum_{j<i}L_j-hP_{i-1}.
$$
These are sums with nonnegative integer multiplicities in the earlier $P_j,Q_j$.

Start with all arcs between distinct vertices. Only deletions are described. Begin with a root. A **donor** is a class of vertices carrying a polynomial label. When selecting a count of donors from a class, use the first members in fixed order. Classes with different labels are distinct even if their polynomials coincide.

An **anchor** for a label $T$ is a single vertex missing the root arc and the arcs from donors in the specified expansion of $(T-1)/y$. For example the term $2h P_i$ calls for $2h$ members of class $P_i$. The donors of label $T$ miss only the arc from that anchor. The following steps give all labels, multiplicities and expansions.

1. Take anchors for $P_i,Q_i$ in increasing order $0\le i\le m-1$, using the two preceding sums. For $i\le r$ give each label $5h$ donors. At $i=m-1$ use only the two anchors.
2. For $1\le k\le v\le r$ take two anchors, with one donor each, for
   $$
    Z_{k,v}^{\pm}=P_v\pm y^kP_{v-k}.
   $$
   Use increasing $v$. In the expansion for $P_v$ change the count of $P_{v-1}$ by $\pm1$ when $k=1$. For $k>1$ replace one occurrence of $P_{v-1}$ by $Z_{k-1,v-1}^{\pm}$. This realizes exactly $(Z_{k,v}^{\pm}-1)/y$.
3. For every $T=P_i,Q_i$ with $0\le i\le r$ take an anchor for
   $$
    U(T)=2P_r-T.
   $$
   Use twice the expansion for $P_r$ minus that for $T$. All counts are nonnegative, at most $4h$ per class. Give $U(P_i)$ exactly $7h+2i$ donors and $U(Q_i)$ exactly $6h$ donors.

These steps use $B_0=2m+r(r+1)+2(r+1)=m^2+m$ anchors. Each count fits the indicated donor class. No source is its own target.

For $0\le i\le m-1$ take two more classes, called $W(P_i)$ and $W(Q_i)$, of sizes $2h$ and $h$. Each member misses the arc from the corresponding anchor. When $i>0$ it also misses one arc from a donor of the preceding label of the same kind, $P_{i-1}$ or $Q_{i-1}$. At the root delete all incoming arcs from these $W$ classes. This witnesses a nonclique.

## Additional vertices and exact rounding

A **sink** for $T$ is a vertex missing the root arc and one arc from a donor of label $T$. No new deletion has a sink as its source. We specify the sink counts so that two aggregate polynomials used in the determinant simplify.

Write $1+b=f+\theta$ with $f=\lfloor1+b\rfloor$, $0\le\theta<1$. Sum over the $B_0$ anchors with labels denoted by $T_A$. Collect
$$
 (1+f)\sum_{i=0}^{r}L_i+\sum_A (T_A-1)/y
       =\sum_{T=P_i,Q_i,\ i\le r} k_T T
$$
using the specified expansions, combining the two signs in each $Z$ pair. Each pair contributes $2(P_v-1)/y$, so the $k_T$ are nonnegative integers. This specifies the counts even if there are linear dependencies among the polynomials. Take $k_T$ sinks for $U(T)$ and put $K_0=\sum_T k_T$. Including their labels in the sum changes it to $2K_0 P_r$.

For the fractional part we construct an exact identity
$$
 \theta\sum_{i=0}^r L_i
   =\sum_{0\le k\le v\le r} I_{k,v}\,y^k P_{v-k}+
       \Delta(y),\qquad
 \Delta(y)=\sum_{k=0}^r\eta_k y^kP_{r-k},\qquad 0\le\eta_k<1.
$$
Use a triangular table whose entry $(k,i)$ multiplies $y^kP_i$ for $k+i\le r$. Start with $3h\theta$ at $(0,i)$ and $-h^2\theta$ at $(1,i-1)$ for $i\ge1$, since $L_i=3hP_i-h^2 yP_{i-1}$.

Process rows in increasing $k$ and within each row in increasing $i$. For entry $a$ save $I_{k,i+k}=\lfloor a\rfloor$. If $i+k=r$, save $a-\lfloor a\rfloor$ as $\eta_k$. Otherwise redistribute that fractional part by the identity
$$
 y^kP_i=y^kP_{i+1}-3h y^{k+1}P_i+h^2y^{k+2}P_{i-1}
$$
with the last term omitted for $i=0$. These entries all come later, proving the identity. The first row receives no negative contributions, so $I_{0,v}\ge0$. Every integer satisfies $|I_{k,v}|\le h^2+3h+2$. Indeed an entry receives at most one contribution of each of the three displayed types. Row 0 has only its initialization and the horizontal contribution. Row 1 has its initialization in place of a contribution of size $h^2$.

For each unit of $|I_{k,v}|$ add a sink for $U(P_v)$. If $k>0$ also add a sink for $Z_{k,v}^{-}$ when $I_{k,v}>0$ or $Z_{k,v}^{+}$ when $I_{k,v}<0$. These additions cancel the integer terms and add $2P_r$ per unit. Set
$$
 H=K_0+\sum_{k,v}|I_{k,v}|,\qquad J=(m-1)(13h+r).
$$
Thus the two aggregate polynomials, with $T_S$ denoting the label supplying sink $S$, are
$$
 \begin{aligned}
 C(y)&=(1+b)(E-1)/y+(F-1)/y+\sum_A (T_A-1)/y+\sum_S T_S\\
     &=(1+b)L_{m-1}+2H P_r+\Delta(y),\\
 D(y)&=(E-1)/y+\sum_{\text{individual donors}} T\\
     &=L_{m-1}+2J P_r.
 \end{aligned}
$$
For the first line use $(F-1)/y=\sum_{i\le r}L_i$. For the second, before the $U$ classes are added, the coefficients at level $i\le r$ are $7h+2i$ for $P_i$ and $6h$ for $Q_i$, since all $Z$ pairs at level $i$ sum to $2iP_i$. Each $U$ class complements these counts exactly.

Let $B$ denote $B_0$ plus the number of sinks. The $W$ and donor classes together have size $D(0)=3h+2J$. Complete the graph by a class of $M=n-1-B-3h-2J$ vertices each missing just the root arc.

## Size bounds

The quantities above obey
$$
 J\le3m^3,\qquad K_0\le145m^3,\qquad H\le272m^3,\qquad
 B\le m^2+m+2H .
$$
Here $m\ge17$, $h=64$, $b<m^2/64$. The bound on $J$ follows by substituting these values. For $K_0$ evaluate its defining sum at zero. Since $P_i'(0)=3hi$, $Q_i'(0)=3hi-h$ for $i>0$, the three steps of anchor creation contribute, respectively,
$$
 h(m-1)(3m-1),\qquad
 6h\sum_{v=1}^r v^2,\qquad
 9h r(r+1)+hr.
$$
The sum is $h(2m^3+3m^2-17m+11)\le140m^3$. The other contribution is $(1+f)3h(m-1)\le5m^3$. The table has $m(m-1)/2$ entries of absolute integer part at most $4290$, costing at most $127m^3$ further units. At most two sinks are used per unit in $H$, proving the last bound. In particular $1+3h+2J\le7m^3$ and $M>0$ at every stated order.

## The positive equilibrium

Put $K=(I-W)/\varepsilon=I+tN+sJ_0$. Write $\mathbf1$ for the all-ones column, $e_0$ for the root vector and $D_0=N-\mathbf1 e_0^T$. Then
$$
 K=I+tD_0+\mathbf1(s\mathbf1^T+t e_0^T).
$$
For a complex variable $z$ use $y=z^2$ and $\mathcal Q=E-zF$. Eliminate all nonroot coordinates of $(I+zD_0)v=\mathbf1$, leaving the root value $v_0$ free. The nonroot equations are triangular with unit diagonal. Set $u=1+zv_0-z$. The value at an anchor of label $T$ is $1-u(T-1)/z$ and that of each corresponding donor is $uT$. This follows inductively from the expansion of $(T-1)/y$ into earlier labels. A sink supplied by $T$ has value $1-zuT$. The last class has value 1.

For the $W$ classes the values are $uP_i,uQ_i$ minus $zuP_{i-1},zuQ_{i-1}$, respectively, with no subtraction for $i=0$. Hence
$$
 \sum_W v=u\big[(E-1)/y-(F-1)/z\big]=u(\mathcal Q-1+z)/y .
$$
The root equation is $(1-z)v_0+z\sum_W v=1$. Substitution gives root coefficient $\mathcal Q$, so $\det(I+zD_0)=\mathcal Q$ and
$$
 u=(1-z+z^2)/\mathcal Q,\qquad v_0=1+(u-1)/z .
$$
These calculations are rational identities.

At $z=t$, induction gives $P_i\ge(1+2ht^2) P_{i-1}$ and $(1+ht^2)P_{i-1}\le Q_i\le P_i$ for $i>0$. Thus $\mathcal Q>E/2$ and $0<u<2t^2/E$. The $Z$ labels lie in $(0,2P_r]$ since $t^{2k}P_{v-k}<P_v$, and the $U$ labels lie in $[P_r,2P_r]$. All donors have labels at most $2P_r$. All anchor labels are at most $P_{m-1}$, since $2P_r<P_{m-1}$. Hence the quantity subtracted from 1 at an anchor is at most $2t/(1+2ht^2)<1$. At a sink it is at most $4t^3/(1+2ht^2)^2<1$. The same induction bounds give $P_i>tP_{i-1}$ and $Q_i>tQ_{i-1}$ for $i>0$, proving positivity in every $W$ class. The root has value $(t-1+u)/t>0$.

Consequently at drive 1,
$$
 x^*=\frac{(s+1)v}{1+s\mathbf1^T v+t v_0}
$$
is positive and solves $(I-W)x^*=\mathbf1$. This is a full-support equilibrium, so there are no off-support inequalities.

## The determinant

Let $x=(1+\lambda)/t$, $z=1/x$ and $y=z^2$. By the matrix determinant lemma,
$$
 \begin{aligned}
 G(x)&=\frac{(1+\lambda)\det(\lambda I+K)}{s(1+\lambda)^n E}
      =\frac{\mathcal Q}{E}\left(bx+\sum_{\rm all}v+bv_0\right)\\
     &= M+B+bx+(1+b)z+F/E-(M+B+1+b)z F/E\\
     &\qquad +(1-z+z^2)(D-z C)/E .
 \end{aligned}
$$
For the last line the donors and $W$ classes contribute $u[D-x(F-1)]$. The anchors and sinks contribute $B-ux[\sum_A(T_A-1)+y\sum_S T_S]$. Insert the formulas for $v_0$ and $u\mathcal Q$. The identity holds by rational continuation even at zeros of $\mathcal Q$.

Put $L=L_{m-1}$. Since $z^2L=E-F$, the same identity is
$$
 \begin{aligned}
 G(x)&=(M+B)(1-zF/E)+bx+F/E\\
     &\quad +[1-(2+b)z+(2+b)z^2]L/E\\
     &\quad +(1-z+z^2)\big[2(J-zH)P_r-z\Delta\big]/E .
 \end{aligned}
$$

## Half-plane bounds

Assume $X=\Re x\ge1/t$. Choose $w$ with $a=\Re w>0$ and $2h\cosh w=x^2+3h$. Such a choice exists since $x^2+3h$ avoids the real interval $[-2h,2h]$. The two roots of $v+v^{-1}=(x^2+3h)/h$ are reciprocal and avoid the unit circle. Take a logarithm of the root outside it. The recurrence gives
$$
 x^{2i}P_i(1/x^2)=h^i\frac{\sinh((i+1)w)}{\sinh w}.
$$
In particular $E\ne0$.

First we show $|zF/E|<1/2$. The identity for this ratio is
$$
 zF/E=\frac{x}{h}\frac{\sinh(mw)}{\sinh((m+1)w)}
 =\frac{x}{h}\left(e^{-w}-\frac{e^{-(m+1)w}\sinh w}{\sinh((m+1)w)}\right).
$$
Always $|x|^2\le h(2\cosh a+3)\le5he^a$. If $a>\log 2$, the ratio of hyperbolic sines is bounded in modulus by $e^{-a}(1+e^{-2ma})/(1-e^{-2(m+1)a})\le(4/3)e^{-a}$. Thus $|zF/E|\le(4/3)\sqrt{5/h}<1/2$.

Otherwise $\cosh a\le5/4$. The real part of $x^2$ is at most $-h/2$, giving $|\Im x|\ge\sqrt{h/2}$ and $|x|\le\sqrt2|\Im x|$. Comparing imaginary parts gives
$$
 X|\Im x|\le h\sinh a,\qquad
 \sinh a\ge 1/(t\sqrt{2h}),\qquad
 |x|\le\sqrt2\,ht\sinh a .
$$
The first term in the identity for $zF/E$ thus costs at most $\sqrt{5/h}$ and the second at most
$$
 \frac{2|x|\cosh a}{h(e^{2(m+1)a}-1)}
 \le\frac{\sqrt2\,t\sinh(2a)}{e^{2(m+1)a}-1}
 \le\frac{\sqrt2\,t}{m+1}.
$$
The last step uses $e^{2(m+1)a}-1\ge(m+1)(e^{2a}-1)$. The sum is less than $1/2$ for $h=64$ and $m\ge8t$.

Next, $(m+1)a>1/2$ in both cases. In the smaller case use $\sinh a\le a\cosh a\le5a/4$ and the lower bound on $\sinh a$. Therefore for $1\le\ell\le m$ and $0\le j\le2\ell$,
$$
 \left|z^j\frac{P_{m-\ell}}{E}\right|
 \le \frac{|x|^{2\ell-j}}{h^\ell}
       \frac{2e^{-\ell a}}{1-e^{-2(m+1)a}}
 \le 4\cdot 5^\ell (5h)^{-j/2}.
$$
In particular $|F/E|\le20$. Since $L=3hF-h^2 z^2P_r$ and $\sqrt{5h}\ge16$, for $0\le j\le2$ we have
$$
 |z^j L/E|\le 80h/16^j .
$$
For the exact rounding remainder take $\ell=k+2$ and exponent $2k+j$, giving for $0\le j\le3$
$$
 |z^j y^k P_{r-k}/E|\le100\,h^{-k}/16^j .
$$
This is why the fractional parts were moved to the last position of each row.

The term with $L$ in $G$ costs at most $80h[1+(2+b)17/256]\le2m^3$ by $m\ge17$ and $b<m^2/64$. Taking $k=0$ in the last bound gives
$$
 |(1-z+z^2)P_r/E|<107,\qquad
 |z(1-z+z^2)P_r/E|<7 .
$$
Summing the geometric series in $h^{-1}$ bounds $|z(1-z+z^2)\Delta/E|$ by $7/(1-1/h)<8$. Together these estimates give
$$
 \Re G(x)>\frac{M+B}{2}+bX-28-2m^3-214J-14H>0 .
$$
Indeed $M+B=n-1-3h-2J\ge(9000-7)m^3$, $J\le3m^3$, $H\le272m^3$. It follows that $\det(\lambda I+K)\ne0$ when $\Re\lambda\ge0$. Since the active Jacobian is $-\varepsilon K$, stability is strict.

## Matching obstruction when the spectral degree is intermediate

For any graph put $A=N+J_0/b$, and let $p$ be the degree of $\det(I+zA)$, equivalently the number of nonzero eigenvalues of $A$ with multiplicity. For the construction above,
$$
 b\,\det(I+zA)=z E G(1/z).
$$
The simplified expression for $G$ shows that the right side is a polynomial of degree exactly $2m+1$. Its leading coefficient is $(M+B+2+b)$ times the leading coefficient of $E$ in $y$. Indeed $L$ has the same leading coefficient as $E$ and has degree $m-1$. The polynomials $P_r,\Delta$ have degree at most $m-2$. Thus this construction lies in the stated range of degrees.

Now take an arbitrary stable full-support nonclique. After rescaling its positive equilibrium, $(I+tN)v=\mathbf1$ for a positive $v$. The common right hand side before rescaling is positive since $I+tN$ has nonnegative entries and diagonal 1. A zero row of $N$ forces the corresponding $v_i=1$, which precludes a nonzero entry in column $i$ since $t>1$. Thus the nonisolated vertices in the missing graph all have an incoming arc. They are nonempty and contain a directed cycle. The Perron eigenvalue $\rho$ of $A$ is greater than 1, by strict entrywise comparison with $N$ and the directed cycle.

Write $z_0=n/b$, $k=p-1$, and denote the nonzero eigenvalues by $x_j+\mathrm i y_j$, with $x_1=\rho$. The trace is $z_0$. Since $K=I+tA$, every real part exceeds $-1/t$. The sum of the positive real parts is therefore at most $V=z_0+k/t\ge\rho>1$. Entrywise nonnegativity gives
$$
 \sum_j y_j^2=\sum_j x_j^2-\operatorname{tr}(A^2)
          \le\sum_j x_j^2-z_0^2 .
$$
When $b$ is an integer, every coefficient of $b\det(I+zA)$ is integral. Terms involving two columns from $J_0$ vanish by multilinearity. The product of the nonzero eigenvalue moduli is consequently at least $1/b$.

For $u\ge0$ put $g(u)=2u^2$ when $u\le1$ and $g(u)=u^2+1+2\log u$ otherwise. Maximizing $\log(x^2+y^2)-y^2$ over $y^2\ge0$ gives
$$
 \log(x^2+y^2)\le y^2-1+g(|x|)-x^2 .
$$
The function $g$ is increasing and convex, with continuous first derivative and $g(0)=0$, so it is superadditive. Sum the inequality over the nonzero eigenvalues. Combine the positive parts by superadditivity and bound each negative part by $1/t$. The product and trace bounds yield
$$
 p-2\log b\le g(V)+2k/t^2-z_0^2
      =2z_0 k/t+(p^2-1)/t^2+1+2\log V.
$$
On any subsequence with $b\sim t^2$ and $n/t^3$ bounded, $z_0=O(t)$. If $\log t=o(p)$ and $p=o(t^2)$ then $V=O(t)$, and division by $p$ gives $1\le 2n/(bt)+o(1)$. This proves the claimed lower limit, including sequences with unbounded order ratios by considering any bounded subsequence.

## Exact finite checks

Run **python3 -I run.py** with Python 3.12. The program uses integers and fractions only. For the uniform theorem it tests the boundary order at $(t,b)=(65/32,1/17),(3,1),(55/13,77/9),(8,40),(35/4,4329/89)$. The nonintegral cases exercise rounding. It also verifies a smaller instance at standard weights with $t=3$, $b=1$, $h=1$, $m=2$, $n=435$. This uses exactly the same graph rule with $M=385$ and is checked directly outside the sufficient parameter bounds.

Within a class every target misses exactly the same individual sources. The image of $A$ therefore consists of class-constant vectors, so reduction to that subspace discards only zero eigenvalues of $A$. Let $w$ be the column of class sizes and $N_c$ the missing counts on the classes. For $b=P/Q$ in lowest terms, the checker constructs the integer polynomial
$$
 T(z)=\det\begin{pmatrix}I+zN_c&z\mathbf1\\-Q w^T&P\end{pmatrix}
     = P\det(I+zA).
$$
Keeping the root and the last coordinate, eliminate every other row in graph order with unit pivots. This leaves a two-by-two determinant with polynomial entries. For the equilibrium take $z=t$ and a right hand side zero except $-P(s+1)/t$ in the last coordinate. The two remaining variables are solved by Cramer's rule. The program verifies positivity and every equation $Kx^*=(s+1)\mathbf1$ exactly. It separately builds $E,F,L,D,C$ by the recurrence and compares every coefficient in $T(z)=QzE G(1/z)$ with the graph computation. All source counts, the absence of loops and the missing arcs at the root are checked.

The stability polynomial after discarding factors of $1+\lambda$ is
$(1+\lambda)^p T(t/(1+\lambda))$ up to positive scaling. The checker clears denominators and uses the Routh array, starting with alternating descending coefficients. Each row is formed by the usual two-row elimination, multiplied by the current positive pivot and divided by the positive gcd. These positive row scalings preserve the first-column sign test. Strict positivity in that column gives Hurwitz stability.

For the standard instance the result is
$$
 \det(\lambda I+K)=(1+\lambda)^{430}
  (\lambda^5+1310\lambda^4+1072\lambda^3+62974\lambda^2+25988\lambda+755929).
$$
A further check constructs the characteristic polynomial on the entire 18-class subspace by Newton identities using traces of powers of $K$. It compares the polynomial with the stated factorization after accounting for the omitted unit eigenvalues of $K$ and certifies all 18 leading Hurwitz determinants by fraction-free elimination.
