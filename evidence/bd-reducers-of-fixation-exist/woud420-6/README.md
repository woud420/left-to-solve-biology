# Which symmetric paths of four cliques reduce fixation?

For positive integers $a,b$, take disjoint cliques of sizes $a,b,b,a$ with
all edges between consecutive cliques. Every edge has weight one. Under
Birth–death updating with one uniformly placed mutant, exactly two members
of this family satisfy $\Phi_G(r)<\Phi_0(r)$ for every positive $r\ne1$.

| $a$ | $b$ | Vertices | Count vectors | Fixed by reversal | Transient orbits |
|---|---|---|---|---|---|
| 6 | 10 | 32 | 5,929 | 77 | 3,001 |
| 21 | 15 | 72 | 123,904 | 352 | 62,126 |

The program checks both examples by the same sparse polynomial method.
The last section excludes all other positive integer pairs by classifying the
neutral tangencies. Every member has $\Phi_G(1)=\Phi_0(1)=1/N$.
A reducer must therefore have matching derivatives at 1, since the
difference of the fixation probabilities has a local extremum there.

This completes the symmetric four-clique path classification proposed in [desk #2456](https://github.com/woud420/left-to-solve-biology/tree/22a7dab7e95a4e978d2c11f47a14e01444fdb143/evidence/bd-reducers-of-fixation-exist/woud420-5). That candidate established the 32-vertex case and left the second neutral tangency open. Here we prove the 72-vertex case, include the exclusion argument and reconstruct both rational functions and certificates with one sparse algorithm. This also extends the weighted examples of [PR 17](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/17), [PR 164](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/164) and [PR 188](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/188).

The separate 32-vertex proof gives stronger relative bounds for that
graph, with constants $1/10$ and $1/210$. Here a single method certifies
the following explicit bounds for both graphs.

$$
 1-\frac{\Phi_G(r)}{\Phi_0(r)}>
 \begin{cases}
 c_-(1-r)^2,&0<r<1,\\
 c_+(r-1)^2/r^4,&r>1.
 \end{cases}
$$

| Vertices | $c_-$ | $c_+$ |
|---|---|---|
| 32 | $2/25$ | $1/500$ |
| 72 | $1/4$ | $3/1000$ |

Run **python3 -I run.py** with Python 3.12 and NumPy. The program checks
the tangency identity and sixteen polynomial comparisons. It prints the
exact interval $[1,1]$ for the existence question. Floating point is used
only to propose integer coefficient arrays. A separate calculation checks
the polynomial identities, integer ranges and strict inequalities.
Every test must pass before the program prints the interval.

## Quotient and exact rational function

Write $s=(a,b,b,a)$, $N=2(a+b)$ and $D_j(t)=1+t+\cdots+t^{j-1}$.
A state $x$ records mutant counts in the four cliques. Permutations within
a clique and simultaneous reversal of the four cliques preserve the graph.
The code identifies the lexicographically smaller of $x$ and its reversal by
their row-major indices. There are $(a+1)^2(b+1)^2$ count vectors and
$(a+1)(b+1)$ fixed vectors. Averaging these two numbers and removing the
two absorbing states gives the transient orbit count $n$ in the table.
The mutant count $k=\sum_i x_i$ is constant on an orbit.

The degree vector $d$ is $(15,25,25,15)$ or $(35,50,50,35)$, respectively.
Multiply transition probabilities by total fitness times the least common
multiple $c$ of these degrees, either 75 or 350. Cancel transitions that
leave the state unchanged. With $e_{ij}=c/d_i$ for $|i-j|\le1$ and zero
otherwise, the rates to add or remove a mutant in clique $j$ are $r a_j(x)$
and $b_j(x)$ respectively, where

$$
a_j(x)=(s_j-x_j)\sum_i e_{ij}x_i,\qquad
b_j(x)=x_j\sum_i e_{ij}(s_i-x_i).
$$

Opposite types guarantee distinct vertices even within a clique. The rates
depend only on counts, and reversal merely reverses the target coordinates.
Let $A,B$ be the diagonal matrices of the sums over $j$ of $a_j,b_j$.
Let $U,V$ contain the same rates in transient destination columns, summed
if targets coincide, with the fitness factor omitted. The vector $h$ of
upward rates exiting to full fixation is $A_{xx}$ at level $N-1$ and zero
elsewhere. Rows $w_0,w_1$ place mass $s_i$ at the orbit of a singleton
mutant or singleton resident, respectively, in clique $i$.

The exact function is specified by the following determinants. Put $L(r)=rA+B-rU-V$ and
$J(r)=\begin{pmatrix}L(r)&rh\\-w_0&0\end{pmatrix}$. Then

$$
F(r)=L(r)^{-1}rh,\qquad
\Phi_G(r)=\frac{\det J(r)}{N\det L(r)},\qquad
P(r)=N r^{N-1}\det L(r)-D_N(r)\det J(r).
$$

Here $F$ is the transient fixation vector by the first-step equations.
The bordered determinant formula follows by elimination of the upper-right
column. The numerator of $\Phi_0-\Phi_G$ is $P$, with positive denominator
$ND_N(r)\det L(r)$ as shown below.
The program computes this quotient symbolically in sparse determinant
form. For either size vector, `rational(Quotient(sizes))` returns $N$
and the coefficient array of $J$. Row $i$ has ten slots. A triple
$(j,c_0,c_1)$ contributes $c_0+c_1 r$ in column $j$, with contributions
to the same column added. The leading $n$ by $n$ submatrix is $L$.
The checker constructs these exact polynomial entries from the chain
and also verifies their action at neutrality on the inverse-degree
fixation vector augmented by $-1$.

## Two linear systems on the unit interval

For low fitness, set $t=r$ and $Y_x(t)=t^{k-N}D_N(t)F_x(t)$.
Then $M(t)Y=hD_N(t)$ where $M(t)=B-U+t(A-V)$. For $t>0$ this matrix is
$S^{-1}L(t)S$ with $S_{xx}=t^{N-k}$. For direct high fitness, take $t=1/r$
and $Y(t)=D_N(t)F(1/t)$ instead. The equation is the same with
$M(t)=A-U+t(B-V)=tL(1/t)$. In either case write $M=M_0+tM_1$.

In the low system write $Y=P_0+(t-1)P_1+(1-t)^2X$.
In the direct high system write $Y=P_0+tP_1+t^2X$.
The program supplies the two vectors as integers divided by a common
denominator. It checks that $M$ applied to the affine part has exactly the
same value and first derivative as $hD_N$ at 1 or 0 respectively. It also
checks $w_0 P_0=N$, $w_0 P_1=0$ and, for low, $w_1 P_0=N(N-1)$,
$w_1 P_1=N\binom{N-1}{2}$. These tests completely justify the affine parts.
The resulting exact equation is

$$
MX=R=hT_N(t)-M_1 P_1,\qquad
T_j(t)=
\begin{cases}
\displaystyle\sum_{i=0}^{j-3}\binom{j-i-1}{2}t^i & \text{low},\\
D_{j-2}(t)&\text{direct high}.
\end{cases}
$$

Indeed, subtracting value and first derivative from $D_j$ leaves
$(1-t)^2T_j$ at 1 or $t^2 T_j$ at 0. The affine part multiplied by $M$
has quadratic coefficient $M_1 P_1$.

The mirror test uses the low system for $1/2\le t\le1$ and starts with a
single resident. Complementing mutant and resident labels exchanges
fitness $r$ with $1/r$, so $F_x(1/t)=1-F_{s-x}(t)$. Thus, writing
$E=n+N-1$, we have the following numerator identities. In each line $M,X$
refer to the indicated system.

| Test | Numerator | Factor | Remaining polynomial $C$ |
|---|---|---|---|
| low | $P(t)$ | $t^{N-1}(1-t)^2$ | $-\det M\, w_0 X$ |
| direct high | $t^E P(1/t)$ | $t^2$ | $-\det M\,w_0 X$ |
| mirror | $t^E P(1/t)$ | $t(1-t)^2$ | $\det M (w_1 X-N T_{N-1})$ |

To verify the reciprocal identities, write $K(t)=tL(1/t)=A-U+t(B-V)$.
Then $\det L(1/t)=t^{-n}\det K(t)$ and
$D_N(1/t)=t^{1-N}D_N(t)$. Hence
$$
t^E P(1/t)=\det K(t)\,[N-D_N(t)w_0F(1/t)].
$$
For mirror we need the determinant of the low system instead.
Complementing counts sends each orbit to another orbit by a permutation
that exchanges $A$ with $B$ and $U$ with $V$. Thus $K(t)$ is permutation
similar to $L(t)$, and its determinant also equals that of the low system.
In the mirror line $N-D_N(t)w_0F(1/t)$ equals
$t(w_1Y-ND_{N-1}(t))$ with the low $Y$. The two $w_1$ identities extract
the double root at 1. The low intervals cover $[0,1]$. The direct high
interval covers $[0,1/2]$ and the mirror intervals cover $[1/2,1]$.
The excluded endpoint $t=0$ is used only for polynomial verification.

## A Bernstein certificate for the numerator

All entries of $\operatorname{adj}M$ have nonnegative power coefficients in
$t$, and $\det M$ has nonnegative coefficients with a strictly positive
constant term. To see this first use $L(t)$ or the direct high matrix.
Expand any principal minor by multilinearity of rows. Each row chooses one
outgoing transition, contributing its rate times the row $e_i-e_j$ if the
destination stays in the minor, or $e_i$ if it exits. A directed cycle
gives determinant zero by summing its rows. An acyclic choice gives one
after simultaneous topological sorting of rows and columns. All rates have
nonnegative coefficients. In the full determinant the constant term is
positive because the transitions at zero strictly decrease or strictly
increase the count, with positive total at every transient state.

For each adjugate entry $(i,j)$ sum over simple paths $i\to j$, multiplying
their rates by the principal minor on the remaining vertices. This identity
follows by taking the coefficient of $-z$ in the determinant after adding
$-z$ in position $(j,i)$. The permutation cycle containing that entry
traces the path, and the sign of the cycle cancels the signs on its other
edges. For $i=j$ this is the complementary principal minor. In the low
system diagonal similarity merely multiplies each adjugate entry by a power
of $t$. The result is polynomial, so no negative exponents survive.

On an interval $t=(p+u)/d$, $-1\le u\le1$, the proposal is a vector
$q(u)=\sum_j y_j u^j/Q$ with integer $y_j$ and $Q=2^{28}$.
For low and direct high define $Z=Mq-R$ and $g=-w_0 q$.
For mirror define $Z=R-Mq$ and $g=w_1 q-N T_{N-1}$.
In both cases the remaining polynomial is exactly

$$
C=(\det M)g+w\,\operatorname{adj}(M) Z,
$$

using $w=w_0$ in the first case and $w=w_1$ in the second.
The checker proves that every component of $Z$ and also $g$ has strictly
positive Bernstein coefficients separately at $u=v$ and $u=-v$,
$0\le v\le1$. Since $t$ has nonnegative degree-one Bernstein coefficients
on each half, every nonnegative power-coefficient polynomial in $t$ has
nonnegative Bernstein coefficients there. Products and sums preserve this
property, by multiplying Bernstein basis functions and elevating degrees.
The positive constant term in $\det M$ and strict bound on $g$ make the
coefficients of $C$ strictly positive. This certifies the numerator after
the displayed endpoint factors without expanding either determinant.

The scalar check actually proves $g/N>c_-$ for low and $g/N>c_+$ for
both reciprocal tests. Therefore $C/(N\det M)$ exceeds the same constant.
To recover the relative deficit, divide the numerator by
$N r^{N-1}\det L(r)$. On the low intervals this leaves the factor
$(1-t)^2$ multiplying $C/(N\det M)$. With $t=1/r$ the factor is $t^2$
in the direct high test and $t(1-t)^2$ in the mirror test.
Both are at least $t^2(1-t)^2=(r-1)^2/r^4$.

## Exact arithmetic and replay

The lift routine substitutes $(p+u)/d$ into $T_j$ by the binomial theorem
and returns integer coefficients with one denominator. For the vector test,
scale the residual by $dQ$. Matrix contributions are exactly
$dM_0 y_j+p M_1 y_j+M_1y_{j-1}$ before the mirror sign reversal.
Missing coefficients are zero. The checker rounds down each scaled
coefficient of $T_N$ and each scaled component of $M_1P_1$ separately.
Consequently every residual coefficient in row $i$ differs from its integer
surrogate by at most $h_i+1$. The checked margin subtracts this allowance
for every coefficient. Strict positivity of the constant coefficient minus
the sum of absolute values of all others gives strictly positive Bernstein
coefficients on both halves, since all Bernstein coefficients of $v^j$ in
any degree at least $j$ belong to $[0,1]$.

For the scalar test the code clears positive denominators exactly. Given
the resulting power coefficients $a_j$ of degree at most $k$, it checks
both signs and every $0\le i\le k$ by computing

$$
 k!\,B_i=\sum_{j=0}^i a_j(\pm1)^j\binom ij j!(k-j)!>0.
$$

This is the power-to-Bernstein conversion. For the quantitative claim the
checker requires each $k!\,B_i$ to exceed $k!$ times $NQ$ times the
corresponding $c_-$ or $c_+$, also multiplying by the cleared denominator
of $T_{N-1}$ in mirror mode. All scalar polynomial arithmetic
uses Python integers. The arrays in the exact comparisons use signed 64-bit integers.
The clique counts and rates have small direct bounds. For example each rate
is at most $21\cdot72\cdot10$, and the computed totals are checked below
$2^{13}$. Affine-part entries before division are below $2^{33}$ by the
displayed code constants and $0\le |x|\le72$. Every vector passed to a
matrix product is checked below $2^{46}$ in absolute value. Each matrix
row has absolute sum below $2^{14}$, so the products are below $2^{60}$.
Weighted sums have total weight at most 72. For the scaled constant term the code
uses integer quotient and remainder before multiplication. Explicit range
checks before scaling bound each of the three matrix terms by $2^{59}$
and each of the two other terms by $2^{58}$. Each combined coefficient is
then checked below $2^{55}$ before accumulation over at most 70 coefficients.
These bounds also protect the absolute values.

For reproducibility the proposal routine uses diagonally scaled BiCGSTAB
to find local Taylor coefficients, biasing the constant term in the desired
direction. Its stopping tests, random restart vectors and rounding affect
only which integer arrays are proposed. The exact tests accept or raise an
exception independently of any floating-point error estimate.

The following argument uses local notation independent of the two finite checks.

## Classification of neutral tangencies in this family

Take the path of four cliques of sizes \(a,b,b,a\), with all edges between
consecutive cliques and positive integers \(a,b\). Exactly two choices have
\(\Phi'_G(1)=\Phi'_0(1)\), namely \((6,10)\) and \((21,15)\).
This classification concerns the necessary tangency test.

Write \(N=2(a+b)\), \(d=a+b-1\), \(D=a+2b-1\), and \(K=aD+bd\).
For vertex \(i\) let \(u_i\) denote its reciprocal degree,
\(t_i=\sum_{j\sim i}u_j\) and \(V=\sum_i u_i=2K/(dD)\).
With mutant indicators \(x_i\), write \(x^{j\gets i}\) for the configuration
after copying \(i\) into \(j\). Multiplying the fixation equations by total
fitness gives the generator \(L+(r-1)U\), where
\[
 Lf(x)=\sum_i\sum_{j\sim i}u_i[f(x^{j\gets i})-f(x)]
\]
and \(U\) inserts the factor \(x_i\) inside the sum. At neutrality the
fixation function is \(f_0(x)=\sum_i u_i x_i/V\), by direct substitution.
The derivative \(f_1\) solves \(-Lf_1=Uf_0\) with zero absorbing values.
The transient system is invertible by absorption, so differentiating is valid.

Put \(\Delta_{ij}=(x_i-x_j)^2\). Then
\(Uf_0=\sum_{\{i,j\}\in E}u_i u_j\Delta_{ij}/V\).
Set \(f_1=\sum_{i<j}u_i u_j w_{ij}\Delta_{ij}/V\), with symmetric \(w\).
Copying into one endpoint of a disagreement replaces that endpoint in
\(\Delta\), with \(\Delta_{ii}=0\). Collecting coefficients gives the
following sufficient equations for distinct \(i,j\).
\[
 (t_i+t_j)w_{ij}
 -\sum_{k\sim i,\ k\ne j}u_k w_{kj}
 -\sum_{k\sim j,\ k\ne i}u_k w_{ki}
 ={\bf1}_{i\sim j}.
\]
Let \(X,Y,Z,W\) be the values for pairs in the same outer clique, in the
same inner clique, in adjacent outer and inner cliques, and across the two
inner cliques, respectively. For the two remaining types, opposite outer
cliques and nonadjacent outer and inner cliques, the first equation for
these types makes their values equal, and the second gives their common
value \((Z+W)/2\). Substitution and multiplication by \(dD\), with an
additional factor of two in row three, give
\(H(X,Y,Z,W)^T=dD\,z\), where \(z=(1,1,2,1)^T\) and
\[
 H=\begin{pmatrix}
 2(D+bd)&0&-2bd&0\\
 0&2(aD+(b+1)d)&-2aD&-2bd\\
 -2(a-1)D&-2(b-1)d&2aD+3bd&-bd\\
 0&-2(b-1)d&-aD&aD+2bd
 \end{pmatrix}.
\]
A nonexistent same-clique pair when \(a=1\) or \(b=1\) has coefficient
zero in the other rows and in the average, so its auxiliary equation is
harmless. Positive diagonal entries and strict row diagonal dominance
give \(\det H>0\) by continuously scaling the off-diagonal entries from zero.

A uniform single mutant makes each \(\Delta_{ij}\) have mean \(2/N\).
Counting pairs therefore gives
\[
 \Phi'_G(1)=\frac{\ell H^{-1}z}{2NK},\qquad
 \ell=(2a(a-1)D^2,\ 2b(b-1)d^2,\ 6abdD+a^2D^2,\
        2b^2d^2+2abdD+a^2D^2).
\]
Since \(\Phi'_0(1)=(N-1)/(2N)\), tangency is equivalent to vanishing
of the following bordered determinant. Put \(c=a-1\),
\(J=ac+5ab+3b(b-1)>0\). The factorization is
\[
 \det\begin{pmatrix}H&z\\ \ell&(N-1)K\end{pmatrix}
 =-16abKJ\left((c+2b)[c(c+3b)+c+2b]-cb^3\right).
\]
The function check_tangencies verifies this polynomial identity by integer
Leibniz expansion on \(\{1,\ldots,12\}^2\). Both sides have total degree
at most eleven. Terms using the bottom-right entry have degree at most
\(4\cdot2+3\), and others at most \(3\cdot2+4\). Interpolation in each
variable proves the identity everywhere.

The last factor cannot vanish at \(c=0\). For \(c>0\), set \(t=c/b\)
and \(u=b/(t+2)\). Its vanishing is equivalent to
\(u^2-(t+3)u-1/t=0\). The discriminant is \((t+1)^2(1+4/t)\), so
\(\sqrt{1+4/t}=1+2/v\) for some positive rational \(v\).
The positive root gives \(t=v^2/(v+1)\), \(u=(v+1)^2/v\), hence
\[
 a=(v+1)(v^2+v+1),\qquad b=(v^2+2v+2)(v+1)/v.
\]
The first identity makes \(v\) a rational root of a monic integer
polynomial, hence an integer. The second forces \(v\mid2\).
Both \(v=1,2\) work by substitution, giving the stated two cases.
