# Quartic order suffices at every legal CTLN weight pair

Write $t=1+\delta/\varepsilon$, $s=1/\varepsilon-1$ and $b=t/s$. The legal range is $t>2$ and $0<b<t(t-2)$. Set

$$
 m=\lceil4t\rceil,\qquad c=64,\qquad S=c\,m(m+1)/2,\qquad d=2S.
$$

**Theorem.** At every legal pair and every integer order
$$
 n\ \ge\ 96m^2d+5S+3m+2
$$
there is a loopless digraph with a strictly stable full-support equilibrium that is a nonclique. The bound is $O(t^4)$ uniformly in $s$.

This improves the uniform order $O(t^5)$ in [candidate #2395, woud420-16](https://github.com/woud420/left-to-solve-biology/tree/5723164d36115a7aad8eba7fb97c6001aa541299/evidence/ctln-target-free-clique-smallest-counterexample/woud420-16). The obstruction in [candidate #2471, woud420-17](https://github.com/woud420/left-to-solve-biology/tree/c19ef4a3b7d428e4ab08d2cdabf434b42d682322/evidence/ctln-target-free-clique-smallest-counterexample/woud420-17) applies to that particular choice of frequencies. Here a Chebyshev recurrence gives a new sequence of frequencies. Adding a single factor realizes an exact polynomial derivative in the residues. A bound on the whole trigonometric sum handles even the closely spaced frequencies. The graph-independent quadratic obstruction in #2471 still leaves a gap. Earlier constructions include [PR #281](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/281) and [PR #283](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/283).

The interval $[1,1]$ answers part (b), existence at $(\varepsilon,\delta)=(1/4,1/2)$ and drive 1. The program gives a separate 45-vertex instance of this graph rule at those weights, with an exact determinant calculation on all 45 vertices. Smaller standard examples already exist, including [PR #54](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/54). The main contribution here is the uniform size theorem. Its proof below is independent of the finite test cases.

## Continuants

Let $E_0=1$, $E_1=1+cy$ and
$$
 E_{j+1}=(2+cy)E_j-E_{j-1},\qquad R=E_m,\qquad E=(1+dy)R.
$$
Taking successive differences and summing gives
$$
 E_i=1+cy\sum_{k<i}(i-k)E_k
     =\sum_{k=0}^i\binom{i+k}{2k}(cy)^k.
$$
The second equality also follows by expanding the generating function
$(1-u)/((1-u)^2-cyu)$ in $u$. In particular $R'(0)=S$.

We will use a positive expansion
$$
 R'/c=\sum_{i=0}^{m-1} h_i E_i
$$
in which the $h_i$ permute $1,\ldots,m$. For $\ell=0,\ldots,m-1$ assign $m-\ell$ to index $i=m-1-2\ell$, reflecting a negative index $i$ to $-1-i$. The two sets of indices have opposite parity and cover the required range.

To verify the expansion, put $2+cy=2\cos(2\theta)$ and write $E_i=\cos((2i+1)\theta)/\cos\theta$, including the reflected indices. The coefficients $U_k$ of $1/(1-(2+cy)u+u^2)$ are $\sin(2(k+1)\theta)/\sin(2\theta)$. Differentiating the generating function gives $R'/c=\sum_{i+k=m-1} E_i U_k$. Multiplying the cosine by the finite geometric sum for $U_k$ gives $E_i U_k=\sum_{\ell=0}^k E_{i+k-2\ell}$. Collecting occurrences proves the identity for generic $\theta$, hence as polynomials.

Define
$$
 T_i=2E_{m-1}-E_i\quad(0\le i<m),\qquad
 H=R'/S,\qquad F=E_{m-1}+dy(5E_{m-1}/4-H/16).
$$
Each $T_i$ has constant coefficient 1 and a nonnegative expansion
$$
 T_i=1+cy\sum_{k=0}^{m-1}\big[2(m-1-k)-\max(i-k,0)\big]E_k.
$$

## Graph

Take all directed arcs between distinct vertices, then delete the incoming arcs listed below. If a count is specified in a source class, use its first members in fixed order. Labels can be assigned by listing the classes and members in the order below.

* Begin with one root. For $i=0,\ldots,m$ add a vertex $A_i$ missing arcs from the root and from $c(i-k)$ members of each $V_k$ with $0\le k<i$. Just after $A_i$ for $i<m$, add $V_i$ of size $2c(m-i)$, each member missing the arc from $A_i$.
* For $i=0,\ldots,m-1$ add $B_i$ missing the root arc and the arcs from $c[2(m-1-k)-\max(i-k,0)]$ members of each $V_k$. Add one $Y_i$ missing the arc from $B_i$.
* Add $W_j$ of size $c(m-j)$ for $0\le j<m$. Each member misses the arc from $A_j$ and, for $j\ge1$, one arc from $V_{j-1}$.
* Add $W_m$ of size $d$. Each member misses the arc from $A_m$ and one arc from $V_{m-1}$. Give $d/8$ members a second missing arc from $V_{m-1}$. On disjoint groups of $8 h_i$ members each, delete one more incoming arc from $Y_i$, for each $0\le i<m$.
* At the root delete the arcs from all the $W$ classes. Add a final class of $M=n-5S-3m-2$ members, each missing just the root arc.

The two types of extra deletions at $W_m$ use $d/8$ and $d/16$ targets respectively. All requested source counts fit and no loop is used. The $V$ classes have total size $2S$ and the $W$ classes have total size $S+d$. This gives the claimed order. In particular the root is missing incoming arcs, so the graph is a nonclique.

## Elimination and existence of the equilibrium

Let $N$ be the matrix of missing arcs, with sources in columns. Use $\mathbf1$ for the all-ones column and $e_0$ for the root coordinate vector. From the CTLN rule,
$$
 K=(I-W)/\varepsilon=I+tN+s\mathbf1\mathbf1^T
   = I+tD_0+\mathbf1(s\mathbf1^T+t e_0^T),\qquad D_0=N-\mathbf1 e_0^T .
$$

For a complex variable $z$, set $y=z^2$, $Q=E-zF$. Eliminate all nonroot coordinates of $(I+zD_0)v=\mathbf1$, using $u=1+zv_0-z$. The nonroot system is triangular with unit diagonal. The displayed expansions of $E_i,T_i$ give
$$
 v_{A_i}=1-u(E_i-1)/z,\quad v_{V_i}=u E_i,\qquad
 v_{B_i}=1-u(T_i-1)/z,\quad v_{Y_i}=u T_i .
$$
The final class has value 1. Each $W_j$ starts with $uE_j$ and loses $zu$ times the polynomial at each extra source. For $j<m$ the sum of these source polynomials with multiplicity is $(E_{m-1}-1)/y$. At $W_m$ their sum is
$$
 (d+d/8)E_{m-1}+8\sum_i h_i T_i
     =d(5E_{m-1}/4-H/16).
$$
Consequently
$$
 \sum_W v=u[(E-1)/y-(F-1)/z]=u(Q-1+z)/y.
$$
The root equation is $(1-z)v_0+z\sum_W v=1$. The coefficient of $v_0$ after substitution is $Q$, so $\det(I+zD_0)=Q$, and
$$
 u=(1-z+z^2)/Q,\qquad v_0=1+(u-1)/z.
$$
These calculations are identities of rational functions.

At $z=t$, $E_j\ge(1+ct^2)E_{j-1}$ for $j\ge1$ by induction. Each $T_i$ lies between $E_{m-1}$ and $2E_{m-1}$, and $H$ is a convex combination of the $E_i$ for $i<m$. Hence $0<t F/E\le 5t/[4(1+ct^2)]<1/2$. Thus $0<uR\le 2t^2/(1+dt^2)<1/2$, making all anchor values strictly positive. Every $W_j$ with $0<j<m$ has value $u(E_j-t E_{j-1})>0$. At $W_m$ the subtracted terms are at most $3tuE_{m-1}<uR$. The remaining values, including $v_0=(t-1+u)/t$, are positive. For drive 1,
$$
 x^*=\frac{(s+1)v}{1+s\mathbf1^Tv+t v_0}
$$
therefore solves $(I-W)x^*=\mathbf1$ with full support. No off-support inequalities remain.

## Characteristic equation

For $\Re\lambda\ge0$ set $x=(1+\lambda)/t$ and $z=1/x$, so $X=\Re x\ge1/t$. Let $B=2m+1$ be the number of anchors $A_i,B_i$, and let $P$ run over their polynomials $E_0,\ldots,E_m,T_0,\ldots,T_{m-1}$. Define
$$
 D=\frac{E-1+2(R-1)}{y}+\sum_{i<m}T_i,\qquad
 C=\frac{F-1+\sum_P(P-1)+(1+b)(E-1)}{y},\qquad
 U=M+B+1+b .
$$
Both $D,C$ have degree at most $m$. The matrix determinant lemma yields
$$
 \begin{aligned}
 G(x)&=\frac{(1+\lambda)\det(\lambda I+K)}{s(1+\lambda)^n E}
      =\frac QE\left(bx+\sum_{\rm all} v+bv_0\right)\\
     &=M+B+bx+(1+b)z+F/E-Uz F/E+(1-z+y)(D-zC)/E.
 \end{aligned}
$$
Indeed the $V,Y,W$ values sum to $u[D-x(F-1)]$ by the preceding elimination, and the anchors contribute $B-ux\sum_P(P-1)$. Insert these sums, $v_0=1+x(u-1)$ and $uQ=1-z+y$ to obtain the last line. This identity holds by rational continuation, including where $Q=0$.

## Real poles in y and their residues

Set $\theta_j=(2j-1)\pi/(2B)$ and $a_j=c/(4\sin^2\theta_j)$ for $j=1,\ldots,m$. The cosine formula gives $R=\prod_j(1+a_jy)$ and $\sum_j a_j=S$. Introduce one more index $\star$ with $a_\star=d=2S$. All $a_\ell$ are distinct, with $16\le a_\ell\le d$. Thus $E$ cannot vanish when $\Re x>0$.

For any polynomial $L$ of degree at most $m$, the partial fractions of $L/E$ are
$$
 \frac{L(y)}{E(y)}=\sum_{\ell}\frac{L(y_\ell)/\sigma_\ell}{1+a_\ell y},
 \qquad y_\ell=-1/a_\ell,\qquad
 \sigma_\ell=\prod_{k\ne\ell}(1-a_k/a_\ell),
$$
as follows by interpolation at these $m+1$ points. Write $\mu_\ell,c_\ell,d_\ell$ for the coefficients corresponding to $F,D,C$. In particular $\sum\mu_\ell=1$.

First consider the factors of $R$ alone. For $j\ne\star$ write $\sigma_j^0=R'(y_j)/a_j$. The cosine formula and $y=-4\sin^2\theta/c$ give
$$
 \sigma_j^0=(-1)^{j-1}\frac{B\sin\theta_j}{2\cos^2\theta_j},\qquad
 \beta_j=\frac{E_{m-1}(y_j)}{\sigma_j^0}=\frac{4\cos^2\theta_j}{B}.
$$
Consequently
$$
 \frac{E_{m-1}}R=\sum_{j=1}^m\frac{\beta_j}{1+a_jy},\qquad
 \frac HR=\sum_{j=1}^m\frac{a_j/S}{1+a_jy}.
$$
Both are positive mixtures with weights summing to one. Let $\beta_\star=0$.

For an ordinary pole, putting $r_j=d/(d-a_j)\in[1,2]$ in the definition of $F$ yields
$$
 \mu_j=(1+r_j/4)\beta_j-\frac{r_j a_j}{16S}.
$$
At $y_\star=-1/d$ the two mixtures have values between 1 and 2. Hence
$$
 \mu_\star=\frac{-E_{m-1}(y_\star)/4+H(y_\star)/16}{R(y_\star)}
 \le-1/8.
$$
Together these give the useful signed estimate
$$
 \mu_\ell\le \tfrac32\beta_\ell-\frac{a_\ell}{8d},\qquad |\mu_\ell|\le 3/2 .
$$
The absolute bound follows because the positive parts sum to at most $3/2$ and the total is 1.

We record bounds for the other two sets of coefficients. At an ordinary pole
$$
 \left|\frac{E_i(y_j)}{\sigma_j^0}\right|
 \le\frac{2\cos\theta_j}{B\sin\theta_j}\le2
$$
for every $0\le i\le m$, since $\sin\theta_j\ge 2\theta_j/\pi$. Also $|\sigma_j^0/\sigma_j|=a_j/(d-a_j)\le 2a_j/d$. At the extra pole $1/2\le R(y_\star)\le1$, using the product bound $R(y_\star)\ge1-S/d$. Since $y_\star$ is between the first root and zero, its angle in the cosine formula belongs to $[0,\theta_1]$, so $0\le E_i(y_\star)\le1$. This proves for all poles
$$
 |E_i(y_\ell)/\sigma_\ell|\le4a_\ell/d,\qquad
 |T_i(y_\ell)/\sigma_\ell|\le12a_\ell/d.
$$
In particular the first bound includes $E_0=1$. Using $0\le R(y_\ell)\le1$ and writing $a=a_\ell$, we obtain
$$
 \begin{aligned}
 |c_\ell|&\le 12(a+m)a/d\le13a,\\
 |d_\ell|&\le a\big[2+(4b+8+16B)a/d\big]\le a\big[2+5m^2 a/d\big].
 \end{aligned}
$$
For the first inequality evaluate $D$ as $a(3-2R)+\sum_i T_i$. For the second use $C=a[(b+2)-F+\sum_P(1-P)]$ at the pole and the bound on $\mu_\ell$. The simplifications use $m\ge9$, $d=64m(m+1)$ and $b<t^2\le m^2/16$.

## Stability

Write $\omega_\ell=\sqrt{a_\ell}$. Expanding $G$ into opposite pairs of poles gives
$$
 G(x)= n+bx+\sum_{\ell,\tau=\pm1}\frac{-e_\ell+\tau\mathrm i f_\ell}{x-\tau\mathrm i\omega_\ell},
$$
where each index $\ell$ contributes both signs and
$$
 2 e_\ell=U\mu_\ell+c_\ell+d_\ell(1-1/a_\ell),\qquad
 2\omega_\ell f_\ell=a_\ell(\mu_\ell+c_\ell)-c_\ell-d_\ell.
$$
To check this, substitute $1/(1+a y)=x^2/(x^2+a)$ into the characteristic equation. The terms in $1/x$ cancel since $\sum_\ell d_\ell/a_\ell=1+b$, by comparing the leading coefficients in $C$ and $E$. The constant is $M+B+1+D(0)=n$. Combining each pair gives the formulas.

Here $U\le n$ since $D(0)=5S+m>b$, and $U\ge96m^2d$. The preceding estimates imply
$$
 \begin{aligned}
 2e_\ell&\le\tfrac32 n\beta_\ell+a_\ell\big[15+5m^2-U/(8d)\big]
       \le\tfrac32 n\beta_\ell,\\
 2|f_\ell|&\le\sqrt{a_\ell}\big[4+13a_\ell+5m^2 a_\ell/d\big]
       \le14a_\ell^{3/2}.
 \end{aligned}
$$
For the second line use $0\le1-1/a_\ell\le1$ in the contribution of $c_\ell$ and $a_\ell\ge16$. In particular $\sum_\ell 2|f_\ell|\le21d^{3/2}$ because $\sum_\ell a_\ell=3d/2$.

It remains to control the positive mixture as a whole. We show
$$
 \left|\frac{z E_{m-1}}R\right|\le \frac{2}{\sqrt c}+\frac{2t}B<\frac12
 \qquad\text{for } \Re x\ge1/t.
$$
Take $w$ such that $2\sinh w=\sqrt c\,z$ and $h=\Re w>0$. To see existence, choose the root of $v-v^{-1}=\sqrt c\,z$ with modulus greater than 1 and let $w$ be a logarithm of $v$. No root has modulus 1 since $\Re z>0$, and the two roots have product $-1$. Then
$$
 \frac{E_{m-1}}R
 =\frac{\cosh((B-2)w)}{\cosh(Bw)}
 =e^{-2w}+\frac{e^{-Bw}\sinh(2w)}{\cosh(Bw)}.
$$
After multiplication by $z$, the first term has modulus at most $2\cosh(h)e^{-2h}/\sqrt c\le2/\sqrt c$. From $x=\sqrt c/(2\sinh w)$ and $\Re x\ge1/t$ we have $|\sinh w|^2\le t\sqrt c\,\sinh(h)/2$. The second term after multiplication has modulus at most
$$
 \frac{8|\sinh w|^2\cosh h}{\sqrt c\,(e^{2Bh}-1)}
 \le\frac{2t\sinh(2h)}{e^{2Bh}-1}\le\frac{2t}B.
$$
The last step uses $e^{2Bh}-1\ge B(e^{2h}-1)\ge B\sinh(2h)$. This proves the bound since $B=2m+1>8t$.

Every $1/(x-\tau\mathrm i\omega_\ell)$ has positive real part, and the magnitude of its imaginary part is at most $1/(2X)$, where $X=\Re x$. Also
$$
 \sum_{\ell,\tau=\pm1}\frac{\beta_\ell}{x-\tau\mathrm i\omega_\ell}
   =2z E_{m-1}/R.
$$
We may therefore use the one-sided estimates on $e_\ell$ even when these coefficients are negative. They give
$$
 \Re G(x)\ \ge\ n+bX-\tfrac32 n\,\Re(z E_{m-1}/R)-\tfrac{21}{2}t d^{3/2}>0 .
$$
Indeed the mixture costs less than $3n/4$. Since $t\le m/4$ and $\sqrt d<9m$ for $m\ge9$, the final cost is at most $(189/8)m^2d<M/4\le n/4$. Hence $\det(\lambda I+K)$ has no zero with $\Re\lambda\ge0$. The active Jacobian is $-\varepsilon K$, so stability is strict. This completes the proof.

## Exact finite certificates

Run **python3 -I run.py** with Python 3.12 and assertions enabled. Only standard library integers and fractions enter the checks. The program checks the uniform construction at $(t,b)=(3,1),(4,4),(9/2,27/4),(8,40),(16,208)$ and checks the smaller standard instance below. In the uniform cases $M=96m^2d$.

For the separate 45-vertex standard example choose $m=2$, $c=1$, $d=7$, $M=21$. Use the same graph rule with the following extra deletions at $W_m$. All seven members miss one arc from $V_{m-1}$ as well as the arc from $A_m$. Exactly one member additionally misses the arc from $Y_0$. There are no second deletions from $V_{m-1}$. This instance is verified directly, outside the estimates for the uniform construction.

The program splits $W_m$ by its incoming counts. On class-constant vectors the action of $N$ is given by these counts with sources in columns. For an arbitrary vector, one application of $K-I$ makes each $V_i$ constant. After a second application every class is constant. Thus the induced operator of $K-I$ modulo class-constant vectors is nilpotent. Passing to the class system loses only eigenvalues 1 of $K$.

Write $w$ for the column of class sizes and $b=p/q$ in lowest terms. With $N_c$ the missing counts, the checker calculates the integer polynomial
$$
 L(z)=\det\begin{pmatrix} I+z N_c&z\mathbf1\\ -q w^T&p\end{pmatrix}
     =p\det\big(I+z(N_c+\mathbf1w^T/b)\big).
$$
It keeps two variables, the root coordinate and the last coordinate. Eliminating every other row in graph order uses only unit pivots and leaves a two-by-two polynomial determinant. For the fixed point use $z=t$ and right hand side zero except $-p(s+1)/t$ in the last row. The same two-by-two system gives the solution by Cramer's rule. The checker verifies every positive coordinate and every equation $Kx=(s+1)\mathbf1$ directly, including the weights and the nonclique condition.

The code independently expands the continuants to check $L(z)=q z E G(1/z)$. For any number $r$ of second deletions and auxiliary group sizes $r_i$ at $W_m$, use
$$
 F=E_{m-1}+y\left[(d+r)E_{m-1}+\sum_i r_i T_i\right],
$$
which follows directly from the incoming counts. The expansion uses the binomial coefficient formula, verifies the derivative identity, and compares every coefficient with the graph elimination.

With $k=\deg L$ the nontrivial stability polynomial is $(1+\lambda)^k L(t/(1+\lambda))$, up to a positive constant. The remaining roots are all $-1$. The checker clears denominators and takes alternate descending coefficients as the first two Routh rows. Each subsequent row is multiplied by the positive pivot and divided by its positive common divisor. Only positive row rescalings are used, so strict positivity in the first column certifies Hurwitz stability.

At standard weights $\varepsilon=1/4$, $\delta=1/2$, the 45-vertex example gives
$$
 \det(\lambda I+K)=(1+\lambda)^{38}
 (\lambda^7+142\lambda^6+201\lambda^5+8360\lambda^4+7748\lambda^3
       +135552\lambda^2+79936\lambda+387793).
$$
As a further independent calculation the checker expands the graph on individual vertices. It reconstructs this entire polynomial by Newton identities from powers of $K$, then checks all 45 leading Hurwitz determinants by fraction-free elimination. No floating-point approximations or numerical root tests are used.
