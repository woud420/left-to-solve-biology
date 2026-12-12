# Simple unweighted Bd reducers with three and four arms

**Two new examples.** Take a central clique with $mb$ vertices, partitioned into $m$ groups of size $b$. For each group add a private clique of size $a$, joining every vertex of that clique to the entire group. There are no other edges and every edge has weight one. Each group together with its private clique is an arm. Call this connected loopless graph $G(m,a,b)$.

Under birth–death updating with one uniformly placed mutant, both graphs below have strictly lower fixation probability than the well-mixed population for **every** $r>0$ except $1$. In particular the second gives an odd-order unweighted reducer. We prove the quantitative bounds

$$
1-\frac{\Phi_G(r)}{\Phi_0(r)}>
\begin{cases}
 c_-(1-r)^2 & 0<r<1,\\
 c_+(r-1)^2/r^4 & r>1 .
\end{cases}
$$

| $m$ | $a$ | $b$ | $N$ | transient orbits | $c_-$ | $c_+$ |
|---|---|---|---|---|---|---|
| 4 | 4 | 6 | 40 | 73,813 | $9/10$ | $1/42$ |
| 3 | 9 | 8 | 51 | 125,578 | $7/10$ | $1/75$ |

**Classification of neutral tangencies.** For arbitrary positive integers $a,b$ and $m\ge2$, a necessary condition for a reducer is met by exactly eight triples, listed below. Every one of them strictly lowers fixation for sufficiently large fitness and for sufficiently small nonzero deviations from neutrality. For orders 110, 147, 252 and 875 we leave the other fitnesses open.

This extends the two-arm path in [desk candidate 2458](https://github.com/woud420/left-to-solve-biology/tree/0b204ccd0bb6b063d72a4fb201b27aec7424d3a7/evidence/bd-reducers-of-fixation-exist/woud420-6), following candidate 2456. We reuse its sparse Bernstein argument, with a new orbit quotient, rational functions and certificates for both graphs. The unrestricted arm count requires a different tangency classification.

Run **python3 -I run.py** with Python 3.12 and NumPy. The final interval $[1,1]$ means existence. Only the proposal of polynomial coefficients uses floating point. All decisions use integer or rational arithmetic.

## Quotient and exact rational functions

Let $s=(a,b,\ldots,a,b)$ and $N=m(a+b)$. Write $x_j$ for the number of mutants in class $j$, with the private clique first in each arm. Permutations within each class and permutations of whole arms preserve the graph. Thus a sorted list of the $m$ pairs of counts specifies an orbit. Each pair $(i,j)$ is encoded as $(b+1)i+j$, with $f=(a+1)(b+1)$ possible codes. The number of transient orbits is $\binom{f+m-1}{m}-2$, using combinations with repetition and omitting both homogeneous states. After a count changes we sort again. The mutant count $k=\sum_i x_i$ is constant on an orbit.

The alternating degrees are $a+b-1,a+mb-1$ with least common multiple $c$ equal to 27 or 32, respectively, in table order. Multiply transition probabilities by total fitness times $c$ and omit holding transitions. Set $e_{ij}=c/d_i$ for classes in the same arm or two central classes, including $i=j$, where $d_i$ is the parent degree. Use zero elsewhere. The rates to add or remove a mutant in class $j$ are $r a_j(x)$ and $b_j(x)$, respectively, where

$$
a_j(x)=(s_j-x_j)\sum_i e_{ij}x_i,\qquad
b_j(x)=x_j\sum_i e_{ij}(s_i-x_i).
$$

Opposite types guarantee distinct vertices even within a clique. The rates depend only on counts and permuting arms permutes the targets accordingly.
Let $A,B$ be the diagonal matrices of the sums over $j$ of $a_j,b_j$.
Let $U,V$ contain the same rates in transient destination columns, summed
if targets coincide, with the fitness factor omitted. The vector $h$ of
upward rates exiting to full fixation is $A_{xx}$ at level $N-1$ and zero
elsewhere. Rows $w_0,w_1$ place mass $s_i$ at the orbit of a singleton
mutant or singleton resident, respectively, in clique $i$.

Write $D_j(t)=1+t+\cdots+t^{j-1}$, so $\Phi_0(r)=r^{N-1}/D_N(r)$. The exact function is specified by the following determinants. Put $L(r)=rA+B-rU-V$ and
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
and the coefficient array of $J$. Row $i$ has $4m+2$ slots. A triple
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
Every rate is at most $9\cdot51\cdot3$, and the computed row totals are checked below $2^{13}$. The affine numerators are below $2^{33}$ using $N\le51$ and the constants in the code. Each vector passed to a matrix product in the exact comparison is checked below $2^{46}$ in absolute value. Both its diagonal and its off-diagonal contribution have absolute value below $2^{59}$. Each weighted sum of orbit values uses total weight $N$. Division with remainder precedes scaling of the constant term. Explicit checks bound each scaled matrix contribution by $2^{59}$, the other terms by $2^{58}$ and each resulting coefficient by $2^{55}$. Summing at most 49 such terms and the rounding allowances is safe. These bounds keep all intermediate operations within signed 64-bit range.

The proposal routine uses diagonally scaled BiCGSTAB for a local Taylor expansion with a bias in the desired direction. The rounded integer arrays must pass all exact checks, independent of numerical convergence.

## Classification for any number of arms

Use local notation in the remaining sections. The following list gives all neutral tangencies with $m\ge2$, sorted by $N=m(a+b)$.

| $m$ | $a$ | $b$ | $N$ |
|---|---|---|---|
|2|6|10|32|
|4|4|6|40|
|3|9|8|51|
|2|21|15|72|
|5|15|7|110|
|7|15|6|147|
|12|16|5|252|
|35|21|4|875|

### Neutral pair equations

For a vertex $i$ let $u_i$ be its reciprocal degree, $t_i=\sum_{j\sim i}u_j$ and $W=\sum_i u_i$. Write $z_i$ for its mutant indicator. The neutral generator $L$ sums the change in a function after copying parent $i$ into $j\sim i$, with weight $u_i$. Write $U$ for the same operator with weights $z_i u_i$. The fixation generator is $L+(r-1)U$ after canceling total fitness. The neutral fixation function is $f_0=\sum_i u_i z_i/W$ by substitution. This gives $\Phi_G(1)=1/N$. By invertibility of the transient system, the derivative $f_1$ at 1 exists and solves $-Lf_1=Uf_0$ with zero boundary values. Consequently a strict reducer must satisfy $\Phi'_G(1)=\Phi'_0(1)=(N-1)/(2N)$.

For symmetric functions on pairs, with diagonal values zero, set

$$
(\mathcal D y)_{ij}=(t_i+t_j)y_{ij}
-\sum_{k\sim i}u_k y_{kj}-\sum_{k\sim j}u_k y_{ik}\quad(i\ne j).
$$

The pair chain can follow a path until the two positions meet, so this killed generator with reversed sign is nonsingular. It is self-adjoint in the inner product over unordered pairs with weights $u_i u_j$, by matching each single-coordinate move to its reverse.

Write $\Delta_{ij}=(z_i-z_j)^2$, $e_{ij}={\bf1}_{i\sim j}$. Then $Uf_0=\sum_{i<j}u_i u_j e_{ij}\Delta_{ij}/W$. Copying into either endpoint in $\Delta$ gives $-L\Delta=\mathcal D\Delta$ as a vector of pair functions. Thus for $v=\mathcal D^{-1}e$, $f_1=\sum_{i<j}u_i u_j v_{ij}\Delta_{ij}/W$ by self-adjointness. As the uniform singleton makes every $\Delta_{ij}$ have mean $2/N$, setting $Y=\mathcal D^{-1}\mathbf1$ gives

$$
\Phi'_G(1)=\frac{2}{NW}\sum_{i<j}u_i u_j e_{ij}Y_{ij}.
$$

Put $Z_i=\sum_j u_jY_{ij}$. Summing the pair equations against $u_j$ over $j\ne i$ gives

$$
W-u_i=\sum_{k\sim i}u_k(Z_i-Z_k)+2u_i\sum_{k\sim i}u_kY_{ik}.
$$

The last two equal contributions arise by excluding $j=i$ from the two coordinate sums. Summing once more, now over $i$, shows that tangency is equivalent to
$\sum_{\{i,j\}\in E}(u_j-u_i)(Z_i-Z_j)=0$.
There are two vertex orbits with different degrees, and edges between them. Hence the criterion is just equality of $Z_i$ on the two orbits.

### Factorization

Put $c=a-1$, $q=mb$, $d=a+b-1$, $D=a+mb-1$. Call the private vertices $A$ and the central ones $B$. Scale $\mathcal D$ by $dD$, so reciprocal degrees become $D,d$. Use pair order $AA,AB,BB$, each with same-arm then different-arm pairs. With $H$ the six-by-six scaled matrix, the last test is $\ell H^{-1}\mathbf1=0$ where

$$
\ell=(cD,(m-1)aD,bd-aD,(m-1)(bd-aD),-(b-1)d,-(m-1)bd).
$$

This row takes the outer minus central difference of $Z$, counting all vertices of each kind. The routine **border** lists the matrix obtained by counting the two coordinate moves. For instance an $AB$ pair in the same arm has off-diagonal entries $-cD,-(m-1)bd,-(b-1)d$ to same-arm $AA$, different-arm $AB$ and same-arm $BB$, respectively. A nonexistent same-arm pair when a class size is one has coefficient zero in the other rows and in $\ell$, and its own positive diagonal supplies an auxiliary equation. Thus $H$ stays invertible.

Write
$$
\begin{aligned}
J_1&=ac+ab(m+1)+b(b-1),\\
J_2&=ac+ab(2m+1)+b(b-1)(m+1),\\
F&=2ac^2+c(5c+4)q+(3c+2)q^2-cbq(q-b).
\end{aligned}
$$

Then
$$
\det\begin{pmatrix}H&\mathbf1\\\ell&0\end{pmatrix}
=-16b(m-1)d^2 J_1J_2 F.
$$

The program checks the identity by fraction-free elimination on $\{2,\ldots,14\}^3$. Every determinant term contains a constant from the last column and six entries of individual degrees at most two in each variable. The right side also has degree at most 12 in each variable, so interpolation proves the identity everywhere. All factors preceding $F$ are nonzero.

### Integer solutions of the last factor

The equation $F=0$ excludes $c=0$. Put $c=gx,q=gy$ with $g>0$ and $x,y$ coprime positive integers. Dividing by $g^2$ gives

$$
xyb(gy-b)=gx(x+y)(2x+3y)+2(x+y)^2 .
$$

Thus $x\mid2$. Equivalently,

$$
b(1-1/m)=(1+x/y)(3+2x/y)+\frac{2(1+x/y)^2}{gx}.
$$

The right side exceeds 3 and is at most 39, so $4\le b\le78$. Also

$$
g=\frac{2(x+y)^2+xy b^2}{x(y^2 b-(x+y)(2x+3y))}.
$$

For $y\ge100$, the bound $x/y\le1/50$ in the preceding equation for $b(1-1/m)$ gives $b\le10$. The numerator in the formula for $g$ is then at most $3.081xy^2$ and the denominator at least $0.89xy^2$, hence $g\le3$. Rearranging gives

$$
[gx(b-3)-2]y^2=(5gx^2+4x+xb^2)y+2(gx^3+x^2)\le268y+56.
$$

The bracket is a positive integer, so $y\le300$ suffices in all cases. The checker enumerates these ranges, requiring a positive denominator, integral $g$ and integral $m=gy/b\ge2$. This gives exactly the eight listed triples.

## Endpoint comparisons for all eight triples

### Near neutrality

Write the Taylor expansion of fixation in $r-1$ as $f_0+(r-1)f_1+(r-1)^2f_2+\cdots$. For each graph **weak** solves

$$
-Lf_0=0,\qquad -Lf_1=Uf_0,\qquad -Lf_2=Uf_1 .
$$

All vanish at no mutants. At full fixation the boundary values are $1,0,0$. Both operators are multiplied by $dD$, clearing the rate denominators.

Here is why the small linear systems in the checker suffice even at order 875. Use the $2m$ class counts as polynomial variables. A single-coordinate change lowers degree by at least one after subtracting the original value. The rates are quadratic, so $U$ raises degree by at most one. In $L$, the rates of increasing and decreasing each count have identical quadratic parts. Their second difference lowers degree by two, and the remaining linear parts multiply first differences. Thus $L$ preserves the degree bound. Both operators preserve invariance under arm permutations.

For each profile of a nonempty subset of at most three vertices, use as basis function the number of mutant subsets of this profile. A profile records the multiset of nonempty pairs of private and central counts in the occupied arms. Its polynomial is the sum over distinct placements of those count pairs of products $\prod_j\binom{x_j}{p_j}$ for placed counts $p_j$. These are precisely the orbit sums of the binomial basis elements of total degree at most three without the constant. No class size is below three in the table. At a configuration of the same size each function equals one on its own profile and zero on the others. At smaller configurations it vanishes. Thus values on profiles through size three determine every invariant polynomial of degree at most three vanishing at zero.

The code evaluates the basis by direct subset counting at configurations through size four, since a transition can add one vertex. At full fixation the count uses $m!/(m-s)!$ placements for $s$ nonempty pairs, divided by factorials of their multiplicities, times the within-class binomial factors. The program solves the equations on all profiles through size three plus full fixation. The actual $f_0$ is linear and $f_1$ has degree at most two by the pair representation, so each successive right-hand side has degree at most three. The equations therefore hold everywhere by the basis argument, and uniqueness identifies each solution. Fraction arithmetic checks consistency including the extra boundary row.

Averaging over singletons, **weak** checks the first two coefficients $1/N,(N-1)/(2N)$ and prints the positive difference between the well-mixed quadratic coefficient $(N-1)(N-5)/(12N)$ and the graph's coefficient. This proves strict reduction sufficiently close to, and on both sides of, neutrality.

### At large fitness

Put $t=1/r$. The extinction equations for the jump chain are analytic at zero, where the chain increases the mutant count at every step until fixation. From $k$ mutants extinction is $O(t^k)$ since every decrease contributes a factor $t$. This also follows recursively in each Taylor order by solving from larger to smaller counts. For a singleton at vertex $i$ the leading term is $t_i t$. For a mutant pair at neighboring vertices $i,j$ the coefficient of $t^2$ is

$$
C_{ij}=\frac{(t_i-u_j)t_j+(t_j-u_i)t_i}{2-u_i-u_j}.
$$

Indeed the two downward rates are $t_i-u_j,t_j-u_i$, and the total upward rate before multiplying by fitness is $2-u_i-u_j$. The second-order singleton coefficient is consequently

$$
u_i\sum_{j\sim i} C_{ij}-t_i^2 .
$$

The first-order coefficients average to one, and **high** checks the displayed second-order coefficients have strictly positive average for each of the eight triples. The well-mixed extinction probability is $t+O(t^N)$, proving strict reduction for sufficiently large $r$.
