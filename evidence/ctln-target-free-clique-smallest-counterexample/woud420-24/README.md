# Stable CTLN noncliques at nearly linear order

Use $t=1+\delta/\varepsilon$, $s=1/\varepsilon-1$, $b=t/s$, so legality means $t>2$, $0<b<t(t-2)$. Write $n_{\min}(t,b)$ for the minimum order of a stable counterexample to the target-free clique conjecture.

**Theorem.** For every sufficiently large real $t$ and every legal real $b$,
$$
 n_{\min}(t,b)\le 2048\,t\log_2 t+256\,bt+O(t).
 \tag{1}
$$
The implicit constant is absolute. More explicitly, take
$$
 h=\lceil\log_2(5t+4)\rceil,\quad q=2^h,\quad k=8h,\quad
 M=\lceil256t\rceil,\qquad S=\lceil256t(k+b)\rceil .
$$
The graph below has
$$
 n=M+S+(q/2+32)+16(q-1)+h+1
 \tag{2}
$$
vertices, with a strictly stable full-support nonclique equilibrium for all sufficiently large $t$, uniformly over $b$.

This improves the $O(t^{3/2}+bt)$ bound of [#2914, woud420-23](https://github.com/woud420/left-to-solve-biology/tree/a2cc0d7f705afdf2a32ec8bed4a7326415a197e0/evidence/ctln-target-free-clique-smallest-counterexample/woud420-23). In particular the following consequences use its Theorem 2 and the all-real lower bound of [#2605, woud420-21](https://github.com/woud420/left-to-solve-biology/tree/9bd9de1ae18544e06cb62618f5a319aa7dbeb16f/evidence/ctln-target-free-clique-smallest-counterexample/woud420-21).

* For $b=O(\log t)$, the minimum lies between $c\,t\sqrt{\log\log t}$ and $O(t\log t)$. In particular its growth exponent is exactly 1, even at fixed $b=1$.
* For fixed $C\ge2$, $0<\eta<1$, and rational $b$ of reduced numerator at most $t^C$ in the range $\log t\le b\le t^{1-\eta}$, we have $n_{\min}(t,b)=\Theta(bt)$. Thus the matching range now starts at logarithmic $b$.
* For any such rational sequence with $1\le b=t^{\alpha+o(1)}$ and $0\le\alpha<1$, the exponent is $1+\alpha$.

Whether a logarithmic factor is necessary at fixed $b$ remains open. For large $b$ one may still use the uniform $(2+o(1))t^2$ bound of [#2616, woud420-22](https://github.com/woud420/left-to-solve-biology/tree/7596f7f3f1ac7b80132ece49919d61ddc734c0eb/evidence/ctln-target-free-clique-smallest-counterexample/woud420-22).

The interval $[1,1]$ certifies part (b), existence at standard $(\varepsilon,\delta)=(1/4,1/2)$. Smaller standard examples were already known, including [PR #54](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/54) and [PR #138](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/138). This result concerns the scaling with weights and makes no claim about a new standard minimum or the five-vertex question.

## Construction

Let $N_{ij}=1$ for a missing arc $j\to i$ between distinct vertices, zero otherwise. The CTLN graph contains the other arcs between distinct vertices. With $J=\mathbf1\mathbf1^T$,
$$
 K=(I-W)/\varepsilon=I+tN+sJ.
$$
We seek $Kx=(1+s)\mathbf1$ with $x>0$ at drive 1 and all eigenvalues of $K$ in the open right half-plane. This gives full support with no off-support conditions and a strictly stable Jacobian $-\varepsilon K$.

We use the four path factors from woud420-23. A new binary tree construction implements their two-step counts. Each path site requires only eight parents per level. The difficulty is that the blocks from different levels have very different sizes. One extra vertex per level and a common class of auxiliary vertices make the unequal block sizes compatible with positive activity. Stability on the class-constant subspace reduces to a polynomial of degree six, even as the number of levels grows. We include all details below.

Let
$$
 c_j=2^j\quad(0\le j<h),\qquad
 a_j=c_j+32\,\mathbf1_{\{j=h-1\}},\qquad
 d=8\sum_j c_j=8(q-1),\quad d'=8\sum_j a_j=d+256 .
$$
We use the following classes. Parents always mean **missing** arcs, that is, the nonzero columns of the target row of $N$.

| Class | Size | Parents of each vertex |
|---|---|---|
| $L$ | $M$ | Four in $L$ and eight in each $H_j$, specified below |
| $A$ | 1 | All of $L$ |
| $T$ | $N_T=q/2+32$ | The vertex $A$ |
| $B_j$, one class per level | 1 | All of $L$ and the first $a_j$ vertices of $T$ |
| $H_j$, one class per level | $8q/c_j$ | Vertex $B_j$ and a block of size $c_j$ in $L$ |
| Sinks | $S$ | Vertex $B_0$ |

Number the vertices of $L$ from 0 through $M-1$. The first $q$ vertices are the leaves of a binary tree in order. Vertex 0 is the reference. Vertices $1,\ldots,m$, $m=q-4$, form four consecutive paths of length $\ell=q/4-1$, where length counts sites. The remaining vertices of $L$ have the same parents as 0. If $D$ is the set of four first sites, the parents within $L$ for any row of $L$ are $D$, replacing the target itself by 0 whenever it belongs to $D$.

At level $j$ partition the $q$ leaves into consecutive blocks of size $c_j$, numbered from 0. Take eight copies of this partition. Each pair (copy, block) gives one vertex of $H_j$, with the specified block as its parents in $L$.

Each vertex of $L$ uses a list of eight excluded leaves, one for each copy. The reference and all vertices past $m$ use eight zeros. A site $i$ on a path uses the following list.

1. Entries 1 and 2 are $i$.
2. Entries 3 and 4 are $i$ unless $i$ is a first site, in which case use 0.
3. Entries 5 and 6 are the predecessor on the path, using 0 if absent.
4. Entries 7 and 8 are the successor on the path, using 0 if absent.

For a copy with excluded leaf $z$, at every level $j$ use the parent in that copy of $H_j$ whose block is the sibling of the block containing $z$. Its index is obtained by toggling the least significant bit of $\lfloor z/c_j\rfloor$. Over all levels these blocks contain every leaf other than $z$ exactly once. Indeed another leaf belongs to the sibling at the highest bit where the two leaves differ.

This completes $N$. All indicated parents are distinct in each row and the diagonal vanishes. Missing arcs witness a nonclique.

## The path factors

The subspace of vectors constant on the $g=2h+4$ classes is invariant under $N$ and $J$. On the quotient $J$ vanishes. Use difference coordinates within each class, relative to vertex 0 for $L$ and within each $H_j$ relative to a single vertex of that level. Differences in $T$ and among sinks receive zero, contributing only zero eigenvalues of the quotient. On the other differences the induced matrix of $N$ has the form
$$
 \begin{pmatrix}A_0&U\\ V&0\end{pmatrix}.
$$
All blocks have constant row sums, so the product $UV$ on differences is the induced action of the two-step counts $L\to H_j\to L$ summed over levels.

On the four paths $A_0$ is diagonal, with $-1$ at the starts and zero elsewhere. The product $UV$ consists of four copies of $-T_0$ with
$$
 T_0=\begin{pmatrix}
 2&2&&\\
 2&4&2&\\
 &\ddots&\ddots&\ddots\\
 &&2&4
 \end{pmatrix}_{\ell\times\ell}.
$$
Indeed the reference receives each nonreference leaf eight times through the tree classes. Each site loses two copies of each path neighbor and four copies of itself, or two copies of itself at a start. Replacements by the reference disappear on differences. All rows and columns of $A_0$ and $UV$ concerning the extra vertices past $m$ vanish.

Let $D_0=\operatorname{diag}(1,0,\ldots,0)$ on one path. Eliminating the tree differences for nonzero spectral parameter $x$ gives the factor $\det(x^2 I-xA_0-UV)$ times a power of $x$. Thus the characteristic polynomial on the entire quotient is
$$
 x^{n-g-8\ell}P_\ell(x)^4,\qquad P_\ell(x)=\det(x^2I+xD_0+T_0).
 \tag{3}
$$

For $\ell\ge8$ all roots of $P_\ell$ have real parts above $-5/(4\ell)$. To see this let $P_\ell(-y)=0$ with $\Re y>0$. Write
$$
 y=\sqrt2(w-w^{-1}),\qquad w=\exp(u+\mathrm i\theta),\quad u>0,\quad\cos\theta>0 .
$$
The two possible $w$ have product $-1$ and neither has modulus 1. For the unchanged diagonal the recurrence
$$
 F_0=1,\quad F_1=y^2+4,\quad F_i=(y^2+4)F_{i-1}-4F_{i-2}
$$
gives $F_i=2^i(w^{2i+2}-w^{-2i-2})/(w^2-w^{-2})$. Thus $P_\ell(-y)=F_\ell-(2+y)F_{\ell-1}=0$ implies
$$
 w^{4\ell}(w-1/\sqrt2)=-(w^{-1}+1/\sqrt2).
$$
Hence $\exp(4\ell u)\le3+2\sqrt2$. We have $\log(3+2\sqrt2)<441/250$ by summing the exponential series through degree 9 and using $\sqrt2<99/70$. Thus $u<1/16$ for $\ell\ge8$. Successive terms of $\sinh u$ have ratios at most $u^2/6$, giving
$$
 \ell\Re y\le2\sqrt2\,\ell\sinh u<
 \frac{(99/70)(441/500)}{1-1/(6\cdot16^2)}<5/4.
$$
Since $\ell\ge5t/4$, equation (3) gives strict stability on the quotient after forming $K$ for all sufficiently large $t$.

## The equilibrium

Write $Q$ for $N$ on the classes, with one row and column per class, and $z$ for the column of class sizes. On this space $J$ acts by $\mathbf1 z^T$. Consider $(I+XQ)^{-1}\mathbf1$, using lower-case symbols $l,a,u,b_j,v_j,r$ for the entries in the order $L,A,T,B_j,H_j$, sinks. The equations give
$$
 a=1-MXl,\qquad u=1-Xa,\qquad b_j=a-a_jXu,\qquad
 v_j=(1+a_jX^2)u-c_jXl,\qquad r=(1+X^2)u.
$$
The last identity uses $a_0=1$. Substitution in the $L$ row gives
$$
 (1+4X-dX^2)l+(kX+d'X^3)u=1.
$$
Since $u=1-X+MX^2 l$ and all the substitutions outside $L$ are triangular with diagonal 1,
$$
 \mathcal D=\det(I+XQ)=1+4X-dX^2+kMX^3+Md'X^5 .
$$
In particular
$$
\begin{aligned}
 P&=\mathcal D l=1-kX+kX^2-d'X^3+d'X^4,\\
 F&=\mathcal D u=1+3X+(M-4-d)X^2+dX^3,\\
 G&=\mathcal D a=1+(4-M)X+(Mk-d)X^2+Md'X^4 .
\end{aligned}
 \tag{4}
$$

Take $X=t$. For all sufficiently large $t$, $\mathcal D,P,F$ are positive. Also
$$
 tF(t)-P(t)=-1+(1+k)t+(3-k)t^2+(M-4+256)t^3-256t^4>0
$$
since $M\ge256t$ and $k=O(\log t)$. Therefore $v_j=u+(a_j-c_j)t^2u+c_j t(tu-l)>0$. The hub entries are positive as well. Indeed $G(t)=(1+o(1))Md't^4$, $F(t)=(1+o(1))dt^3$ and $a_j\le q/2+32\le5t+36$, so $a_j t F(t)/G(t)\le5/256+o(1)$. All estimates are uniform over the levels. This proves strict positivity of the vector $y=(I+tQ)^{-1}\mathbf1$. At drive 1 the class activities
$$
 x=\frac{(1+s)y}{1+s z^T y}
$$
solve the required fixed point equations.

## Stability on the classes

Write $R=16(q-1)$ for the total size of the tree classes. Their size-weighted sums of $c_j$ and $a_j$ are respectively $kq$ and $kq+512$. Also $\sum_j a_j=q+31$. Summing the class expressions in (4) gives
$$
 E=\mathcal D z^T(I+XQ)^{-1}\mathbf1
 = [N_T+R+S-(q+31)X+(S+kq+512)X^2]F
 +(M-kqX)P+(h+1)G .
$$
The rank-one determinant formula gives
$$
 f(X)=b\det(I+X(Q+\mathbf1 z^T/b))=b\mathcal D+XE.
 \tag{5}
$$
This has degree at most six. We show $w^6 f(1/w)$ is Hurwitz for all sufficiently large $t$, uniformly in $b$. Then all nonzero eigenvalues of $Q+\mathbf1 z^T/b$ have positive real parts. Adding the identity after multiplying by $t$ gives strict stability for $K$ on this space, including at zero eigenvalues of $Q+\mathbf1 z^T/b$.

Consider any sequence $t\to\infty$ and legal $b$. On a subsequence write
$$
 q/t\to\sigma\in[5,10],\qquad b/(k+b)\to\beta\in[0,1],\qquad
 D_*=8\sigma,\qquad B=256,\qquad C=B-D_* .
$$
It suffices to obtain strict stability eventually on each such convergent subsequence, since a sequence of failures would have one too.

Let $p_i=[X^i] f(X)/S$. Thus $p_0,\ldots,p_6$ are the descending coefficients of the polynomial to be tested after positive rescaling. The following limits follow by collecting powers in (4) and (5).
$$
\begin{aligned}
 t p_0&\to\beta/B,\qquad p_1\to1,\\
 p_2&\to 3-\big[(9B/8+\sigma)(1-\beta)+D_*\beta\big]/B,\\
 p_3/t&\to C,\qquad p_4/t\to D_*,\\
 p_5/t&\to C+Z,\qquad p_6/t\to D_*,\\
 Z&=D_*[\beta+(1-\beta)/4]>0 .
\end{aligned}
 \tag{6}
$$
For more detail, $M/t\to B$, $S/(t(k+b))\to B$, $d/t,d'/t\to D_*$ and $(h+1)/k\to1/8$. In $p_2$ the terms besides the limiting 3 come from $-Mk-kq-(h+1)M-bd$ divided by $S$. In $p_3/t,p_4/t$ only the $SF$ term of $E$ contributes in the limit. For $p_5/t$ the terms that survive after dividing by $St$ are
$$
 (S+kq)(M-d)+kq d'+(h+1)Md'+bMd'.
$$
Their limit is $C+(1-\beta)(\sigma+D_*/8)+\beta D_*=C+Z$. In $p_6/t$ the numerator is $(S+kq+512)d-kq d'$, giving the last limit.

The Routh array starts with rows $(p_0,p_2,p_4,p_6)$ and $(p_1,p_3,p_5,0)$. Each next row subtracts from the earlier of the preceding two rows the later one multiplied by the ratio of their first entries, then deletes the first coordinate and appends zero. The third row has first entry tending to
$$
 U=3-\frac{(9B/8+\sigma)(1-\beta)+D_*\beta+\beta C}{B}
 =2-\frac{(B/8+\sigma)(1-\beta)}{B}>1 .
$$
Its second and third entries divided by $t$ tend to $D_*,D_*$. Apply the recursion and divide each resulting row by $t$ for its limit. Omitting the trailing zeros, the last four limits in order are
$$
 (V,V+Z),\quad (D_*,D_*),\quad (Z),\quad (D_*),
 \qquad V=C-D_*/U.
$$
Indeed the fourth row subtracts $D_*/U$ from each of $C$ and $C+Z$ in the limit. The fifth has the two leading limits of the third row after deleting its first entry, since the multiplier is $O(1/t)$. The sixth starts with $(V+Z)-V=Z$, and the seventh retains $D_*$. Here $V>0$ since $40\le D_*\le80$ and $C\ge176$.

All first entries are strictly positive for sufficiently large $t$, using $p_0=b/S>0$ even when $\beta=0$. This proves the Hurwitz test and completes the proof of (1).

## Exact finite checks

Run `python3 -I run.py` with Python 3.12 and assertions enabled. It uses the standard library with integer and exact rational arithmetic. The finite examples are checked directly, independently of the unspecified threshold in the asymptotic proof.

| $t$ | $b$ | $h$ | $n$ | $(\varepsilon,\delta)$ | Classes | Path degree |
|---|---|---|---|---|---|---|
| 3 | 1 | 5 | 32806 | $(1/4,1/2)$ | 14 | 14 |
| 12 | 4 | 6 | 163895 | $(1/4,11/4)$ | 16 | 30 |

The checker constructs every missing-parent list, checks that the graph is loopless with a missing edge, verifies all class rows, and checks the actual two-step counts and difference action producing (3). It solves the fixed point equations on the classes and checks them by substitution and against the explicit activities. The first graph has minimum activity $45400/11693998357$. Both supports are full, so there are no outside inequalities.

On the classes the program computes the characteristic polynomials by Newton's identities from traces. It checks $\mathcal D$ and (5) on the concrete matrices, then tests both the reversed degree-six polynomial and the characteristic polynomial for the negative of the class restriction of $bK$. On the quotient the nontrivial factor is $t^{2\ell}P_\ell(-(Y+1)/t)$ with multiplicity four. This is computed by recurrence and checked against direct determinants at $2\ell+1$ distinct arguments. By (3) the other quotient factor is $(Y+1)^{n-g-8\ell}$. The tests use exact Routh-Hurwitz determinants, with all leading minors checked positive by fraction-free elimination. The script also checks the rational inequalities in the path estimate and prints the certified interval.
