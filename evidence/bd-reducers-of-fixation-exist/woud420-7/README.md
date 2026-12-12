# A weighted Bd reducer of fixation at every order from four onward

**Theorem.** For every integer $N\ge4$ the loopless complete graph with the positive integer weights below satisfies
$\Phi_G(r)<\Phi_0(r)$ for all $r>0$ except $1$ under birth–death updating with uniform initialization. The interval $[1,1]$ denotes existence.

The graph is from [desk candidate 2226](https://github.com/woud420/left-to-solve-biology/tree/3066eda388470c5b39906327340b659592153b2c/evidence/bd-reducers-of-fixation-exist/woud420-3), which proved this through order 150 and obtained local comparisons at neutrality and at large fitness for larger orders. Here we close the remaining range of **all orders and all fitnesses**. The proof uses one polynomial for a pair of reciprocal fitnesses. A two-dimensional recurrence for its coefficients controls both endpoint derivatives. The integer checks for this argument are polynomial identities and inequalities in two indeterminates, independent of the population size.

## The graph and its exact rational function

Write $N=b+2$. Split the vertices into a pair $A$ and a class $B$ of size $b$. Set

$$
P=b(b+1),\qquad Q=2(P-1),\qquad V=b^2-2,\qquad
W=Q+bP=2Q+(b-1)V.
$$

The weights on $AA,AB,BB$ edges are respectively $Q^2,PQ,PV$. Thus the probability of choosing target $v$ given parent $u$ is $w_{uv}/W$, where $w_{uv}$ is $Q,P,Q,V$ for the respective ordered classes $AA,AB,BA,BB$ and $u\ne v$.

Permutations within classes preserve the chain, so the mutant counts $(i,j)$ in $A,B$ give an exact quotient. Put $k=i+j$. Multiplying each harmonic equation by total fitness times $W$ cancels the holding terms and leaves the four rates

$$
\begin{array}{c|l}
i\to i+1 & r(2-i)kQ\\
j\to j+1 & r(b-j)(iP+jV)\\
i\to i-1 & i(N-k)Q\\
j\to j-1 & j((2-i)P+(b-j)V).
\end{array}
$$

Order the $3(b+1)-2$ transient states by increasing $j$ then $i$. Let $L$ have the sum of all four rates on its diagonal and negative rates to transient neighbors elsewhere. Let $z$ be the column of rates directly to fixation and $\omega$ the row with entries $2,b$ at $(1,0),(0,1)$ and zero elsewhere. The exact rational function for **any** $b$ is

$$
J=\begin{pmatrix}L&z\\-\omega&0\end{pmatrix},
\qquad
\Phi_G(r)=\frac{\det J}{N\det L},\qquad
\Phi_0(r)=\frac{r^{N-1}}{D_N(r)},\qquad D_N(r)=\sum_{j=0}^{N-1}r^j .
$$

Indeed $L^{-1}z$ gives the absorption probabilities and the block determinant gives the stated average. Dividing $L$ by its diagonal row by row gives $I-T$ for the transient jump matrix $T$. Each transient state has a positive-probability path to absorption for $r>0$, so some power of $T$ has maximum row sum less than one. Thus $I-sT$ is nonsingular for $0\le s\le1$, giving $\det L>0$ by continuity.

### Direct Bernstein certificates and replay

Run **python3 -I run.py** in this directory. It needs only the standard library. The direct part rebuilds the quotient from the weights by counting ordered parent and target class pairs. It expands both determinants for $b=2,\ldots,7$ and for $b=149$ ($N=151$, an explicit new witness). Run **python3 -I run.py --graph 149** for the graph and sparse $J$ with triples $(\text{zero-based column},c,d)$ denoting $c+dr$. Use **python3 -I run.py --coefficients 149** to print $\det J,N\det L$ and the following quotient in ascending powers.

$$
G_b(r)=\frac{Nr^{N-1}\det L-D_N(r)\det J}{(r-1)^2}.
$$

The determinant expansion stores each prefix of rows by the set of columns used. Appending column $j$ contributes one new inversion for each used column greater than $j$. We discard a prefix as soon as a missing column has passed its last possible row. These operations give precisely the signed Leibniz expansion. For $J$ the last row moves to the front with the corresponding sign correction. All coefficients use unbounded integers. Two synthetic divisions verify zero remainders. The coefficients of $G_b$ are nonnegative with at least one positive. Equivalently for degree bound $d$ the polynomial $(1-u)^d G_b(u/(1-u))$ has these coefficients divided by $\binom di$ in Bernstein basis, proving strict positivity for $0<u<1$. This suffices for the six smallest orders. The next argument proves every $b\ge8$, including the separately expanded example.

## Reciprocal fitnesses as endpoint derivatives

Fix $0<t<1$ and write

$$
h=\frac{1-t}{1+t},\qquad
\alpha=1-h,\qquad \beta=1+h,\qquad c=\alpha\beta=1-h^2,\qquad t=\alpha/\beta.
$$

For a mutant set $S$ let $F_r(S)$ be its fixation probability. With $\Omega$ the vertex set, define

$$
G(S)=t^{-|S|}\big[1-(1-t^N)F_{1/t}(S)\big],\qquad
G(\varnothing)=G(\Omega)=1.
$$

Give each vertex $v$ a variable $Y_v$, equal to $\beta$ for mutants and $\alpha$ for residents. Since $\alpha\ne\beta$, $G$ has a unique multilinear interpolation in this grid. Write

$$
G=\sum_{T\subseteq\Omega} m_T Y_T,\qquad Y_T=\prod_{v\in T}Y_v,\qquad
p(x)=\sum_T m_T x^{|T|}=\sum_{k=0}^N p_k x^k .
$$

In particular $p(\alpha)=p(\beta)=1$. The derivative on the diagonal is the sum of the partial derivatives. Multiplying by $\beta-\alpha$ gives the sum of the single-vertex changes at either endpoint. With $F_{1/t}(\Omega\setminus S)=1-F_t(S)$ by exchanging types, this gives

$$
\begin{aligned}
(\beta-\alpha)p'(\alpha)
 &=N t^{-1}(1-t^N)\big[\Phi_0(1/t)-\Phi_G(1/t)\big],\\
(\beta-\alpha)p'(\beta)
 &=N t^{1-N}(1-t^N)\big[\Phi_0(t)-\Phi_G(t)\big].
\end{aligned}
$$

It remains to prove that both derivatives are positive.

## The coefficient equations

Transform the harmonic equations for $F_{1/t}$ using the definition of $G$. The resulting operator $\mathcal D$ satisfies $\mathcal D G=0$. For every opposite-type ordered pair $(u,v)$ it adds $w_{uv}$ times

* $\alpha G(S\cup\{v\})-\beta G(S)$ for a mutant parent,
* $\beta G(S\setminus\{v\})-\alpha G(S)$ for a resident parent.

Indeed substituting $t^{|S|}G(S)$ for the affine function of fixation and multiplying the equation by $\alpha t^{-|S|}$ gives these terms. Same-type pairs contribute zero. On a monomial containing $Y_v$ the two terms cancel exactly. Otherwise the factor is $Y_v-Y_u$, including for same-type pairs. Thus

$$
\mathcal D Y_T=\sum_{v\notin T}\sum_{u\ne v} w_{uv}(Y_v-Y_u)Y_T,
\qquad Y_u^2=2Y_u-c.
$$

From now on let $k=|T|$, $i=|T\cap A|$, $j=k-i$ and suppress $k$ in the following rates.

$$
\begin{aligned}
a_i &=i[(2-i)Q+(b-j)P],&
d_i &=j[(2-i)Q+(b-j)V],\\
R_i &=a_i+d_i,&
u_i &=(2-i)[iQ+jP+b(Q-P)],\\
R_i-u_i&=(b-j)[jV+iQ-2(Q-P)].
\end{aligned}
$$

The total coefficients to remove one $A$ or $B$ variable are $c a_i,c d_i$, and the unchanged coefficient is $-2R_i$, by the square identity. To add a vertex $v\notin T$, its coefficient is the total incoming weight at $v$ minus its outgoing weight to other vertices outside $T$. Summing by class gives $u_i,R_i-u_i$, respectively. These last coefficients can be signed. All rates vanish at $k=N$. At $k=0$ we have $R_0=0$ and $u_0=2b(Q-P)$.

Put $m_{k,i}=\sum_{T:\,|T|=k,\,|T\cap A|=i}m_T$ with missing classes zero. Since the multilinear coefficients of $\mathcal D G$ vanish, summing at each degree gives

$$
s_k=\sum_i R_i m_{k,i},\qquad
2s_k=s_{k-1}+c s_{k+1}\quad (1\le k<N),\qquad s_0=s_N=0 .
$$

Since $0<c<1$, the maximum of $|s_k|$ must be zero. At $k=1$ both legal rates $R_i$ equal $W$, so $p_1=0$.

Define the column $H_k=(R_0m_{k,0},-R_2m_{k,2})^{\mathsf T}$, taking absent entries as zero. If $H_k=(x,y)^{\mathsf T}$, the three values $R_i m_{k,i}$ are $(x,y-x,-y)$. In particular $H_1$ has only its first coordinate and $H_{b+1}$ only its second. Collecting coefficients for the two outer classes after increasing or decreasing the degree gives

$$
U_k=\begin{pmatrix}1-u_0/R_0&0\\ u_1/R_1&1-u_1/R_1\end{pmatrix}
\quad(1\le k\le b),\qquad
V_k=\begin{pmatrix}1-a_1/R_1&a_1/R_1\\0&1-a_2/R_2\end{pmatrix}
\quad(2\le k\le b+1).
$$

All these denominators are positive because $R_i$ counts the outgoing cut weight for a nonempty proper set. Both matrices use the rates at their source level. For $e_1=(1,0)^{\mathsf T}$,

$$
\begin{aligned}
2H_1&=-2b(Q-P)p_0 e_1+cV_2H_2,\\
2H_k&=U_{k-1}H_{k-1}+cV_{k+1}H_{k+1}\quad(2\le k\le b+1),
\end{aligned}
$$

where the upper term is omitted at $k=b+1$.

## A cone for each degree

Use the maximum norm, with matrix norm the maximum absolute row sum. The $V_k$ are nonnegative of norm at most one directly from the rates. The polynomial checks below verify the same for $U_k$ when $k\ge3$, and $\|U_2\|\le1$ even allowing its first entry to be negative.

First, $H_1$ is a **negative** multiple of $e_1$. If it vanished, the recurrence for levels $2,\ldots,b+1$ would force them all to vanish by the maximum norm bound $(1+c)/2<1$. The first equation then gives $p_0=0$, so $p(x)=p_Nx^N$ in contradiction to its equal nonzero endpoint values. The first coordinate is continuous in $t$ by the finite harmonic system and interpolation. As $t$ decreases to zero the transformed system for $G$ has a nonsingular limit. Indeed $\alpha\to0$ and $\beta\to2$, so at each transient set the only off-diagonal terms remaining are to smaller sets and the diagonal is minus twice the total upward cut weight. The boundary values stay fixed. Thus $G$ and its interpolation coefficients have finite limits, the nodes tending to $0,2$. It follows that $p_0\to1$ and $H_1\to-b(Q-P)e_1$. Since $Q>P$, the sign holds throughout.

For $3\le k\le b$ define

$$
K_k=\{(x,y)^{\mathsf T}: y\ge0,\ x+\gamma_k y\ge0\},
\qquad
\gamma_3=\frac{2b-3}{3b},\quad \gamma_k=\frac2k\ \ (k\ge4).
$$

At $k=b+1$ use the ray $K_{b+1}=\{(0,y)^{\mathsf T}:y\ge0\}$. We will show $H_k\in K_k$ for $k\ge3$ with $H_3\ne0$. Eliminate level two to obtain

$$
M H_3=U_2U_1H_1+2cV_4H_4,\qquad M=4I-cU_2V_3.
$$

We have $\|M^{-1}\|\le1/(4-c)$ by a geometric series and $\det M>0$ by continuity from $c=0$. The following finite polynomial inequalities are checked in **run.py**.

1. **check_source** verifies the norm bound on $U_2$ and
   $-\operatorname{adj}(M)U_2U_1e_1\in K_3$ with strictly positive second coordinate, as well as $\operatorname{adj}(M)V_4 K_4\subseteq K_3$. The adjugate is affine in $c$ for this two-by-two matrix, so checks at $c=0,1$ suffice.
2. **check_transport** verifies the sign and norm bounds for $U_k$ at $3\le k\le b$ and
   $U_k K_k\subseteq K_{k+1}$ for that range. It also verifies $V_k K_k\subseteq K_{k-1}$ for $5\le k\le b+1$.

Iterate on levels $3,\ldots,b+1$ starting from zero, using the solved equation with $M^{-1}$ at level three and the recurrence divided by two above that. This is a contraction since
$\max(2c/(4-c),(1+c)/2)<1$. It preserves the product of the closed cones by the checks just stated and the sign of $H_1$. Hence the actual solution has the desired cone property, with a strictly positive second coordinate at level three from its source term. Also

$$
H_{k+1}-\tfrac12 U_k H_k\in K_{k+1}\qquad(3\le k\le b).
$$

## Two moment inequalities

For a function $f(k,i)$ set

$$
\begin{aligned}
\mathcal L f(k,i)&=a_i f(k-1,i-1)+(R_i-a_i)f(k-1,i),\\
\mathcal T f(k,i)&=u_i f(k+1,i+1)+(R_i-u_i)f(k+1,i)
                   -2R_i f(k,i)+\mathcal L f(k,i).
\end{aligned}
$$

Terms of zero coefficient may be dropped. Weighting the coefficients of $\mathcal D G$ by $f$ and summing gives

$$
\sum_{k,i}m_{k,i}\mathcal T f(k,i)=h^2\sum_{k,i}m_{k,i}\mathcal L f(k,i),
$$

because decreasing the degree carries the factor $c=1-h^2$. Choose the quadratic

$$
f(k,i)=\frac{Pk^2-(b+1)i(k-1)+i(i-1)}{PQ}.
$$

It satisfies $\mathcal T f(k,i)=k(N-k)$, an identity verified by **check_adjoint** after multiplying by $PQ$ for each $i=0,1,2$. The right side of the sum identity receives no contribution from $k=0,1,N$. At $k=2$, $\mathcal L f=R_i/Q$ and $s_2=0$.

For $3\le k\le b+1$ define rows

$$
[v]_k=\left(\frac{v(k,0)}{R_0}-\frac{v(k,1)}{R_1},
\quad \frac{v(k,1)}{R_1}-\frac{v(k,2)}{R_2}\right),
$$

setting the first entry to zero at $k=b+1$. Then $[v]_kH_k=\sum_i v(k,i)m_{k,i}$. Use

$$
D_k=[k(N-k)]_k,\qquad B_k=[\mathcal L f]_k,\qquad
C_k=-(k-1)(k-2)D_k-6B_k .
$$

The checker **check_moments** verifies the following.

* $-D_k$ and $B_k$ are strictly positive on $K_k\setminus\{0\}$ for $k\ge3$.
* $C_k$ is nonnegative on $K_k$ for $k\ge4$.
* Form the rows $T_7=C_7$ and $T_j=C_j+T_{j+1}U_j/2$ for $j=6,5,4,3$. Then $T_3$ is strictly positive on $K_3\setminus\{0\}$.

By the transport inclusions, $T_j$ is nonnegative on $K_j$ at $4\le j\le7$. Using $H_{j+1}-U_jH_j/2\in K_{j+1}$ successively therefore gives

$$
\sum_{k=3}^{b+1} C_k H_k\ \ge\ \sum_{k=3}^7 C_k H_k\ \ge\ T_3 H_3>0 .
$$

### How the infinite ranges are checked

All computations here are sparse polynomials with integer coefficients in formal $X,Y$. Equality requires all coefficients to vanish. Nonnegativity requires every coefficient nonnegative after the indicated substitutions with $X,Y\ge0$. Strict positivity additionally requires a positive constant coefficient. No fitting or sampling is used.

For $\gamma_k=n/d$, the cone has generating columns $(1,0)^{\mathsf T},(-n,d)^{\mathsf T}$ and membership tests $(d,n),(0,1)$. Thus a matrix inclusion amounts to testing each target row on the images of the source columns. At the top only $(0,1)^{\mathsf T}$ is needed as a generator. The first row of $U_b$ vanishes, also checked. The positive denominators cleared from $U_k,V_k$ are $R_0 R_1,R_1 R_2$, respectively. In **check_source** the adjugate uses $M$ multiplied by the product of the two denominators, a positive scaling. The common denominator for $D_k,B_k,C_k$ is $PQR_0R_1R_2$, omitting $R_0$ at the top. The row recursion for $T_j$ clears denominators at each step.

* For the source, the top, the combined row $T_3$, and upward transport at $k=3,4,5,6$ use $b=8+X$.
* For the remaining upward transport use $k=7+X$, $b=k+Y$. For downward transport below the top use $k=5+X$, $b=k+Y$.
* For $-D_k,B_k$ below the top use $k=3+X$, $b=k+Y$. This tests the larger cone $\gamma=2/3$ at degree three, which contains $K_3$. For $C_k$ below the top use $k=4+X$, $b=k+Y$.

These ranges include every required integer pair.

## Signs of the two derivatives

Consider

$$
g(x)=(N-1)p'(x)-x p''(x)=\sum_{k=2}^{N-1} k(N-k)p_k x^{k-1},
$$

using $p_1=0$. For $k\ge3$ the coefficient $k(N-k)p_k=D_kH_k$ is nonpositive and it is strictly negative for $k=3$. The quadratic identity and the combined row bound give

$$
g(1)=h^2\sum_{k=3}^{b+1} B_kH_k>0,\qquad
-g''(1)-6g(1)/h^2=\sum_{k=3}^{b+1}C_kH_k>0 .
$$

All even derivatives at $1$ of order at least two are nonpositive. Integrating the Taylor polynomial on the symmetric interval $[1-h,1+h]$ yields

$$
\frac{1}{2h}\int_\alpha^\beta g(x)\,dx
\le g(1)+\frac{h^2}{6}g''(1)<0 .
$$

Since $g(x)/x$ strictly decreases for positive $x$, $g$ changes sign exactly once on this interval, from positive to negative. Weighting by the increasing function $1-(\alpha/x)^N$ keeps the integral strictly negative, as seen by comparing with the constant weight at the sign change.

For the other endpoint write

$$
g(x)=g(1)x+\sum_{k=3}^{N-1} c_k x(1-x^{k-2}),\qquad c_k=-k(N-k)p_k\ge0 .
$$

The integral with weight $(\beta/x)^N-1$ is **strictly positive**. The first term already gives a positive integral. In each other term the weighted arithmetic–geometric mean inequality gives

$$
1-x^{k-2}\ge \frac{k-2}{N-2}(1-x^{N-2}).
$$

Now

$$
x\big((\beta/x)^N-1\big)(1-x^{N-2})
=(\beta^N/x-x^{N-1})(x^{2-N}-1).
$$

The first factor is nonnegative and decreasing. The second is decreasing and convex, vanishing at one. For $0\le u\le h$ the sum of the second factor at $1-u,1+u$ is nonnegative by convexity, and the larger first factor multiplies the nonnegative summand. Pairing these points proves the asserted integral bound.

Finally $(p'(x)/x^{N-1})'=-g(x)/x^N$. Integrating twice with $p(\alpha)=p(\beta)$ gives

$$
\begin{aligned}
(\beta^N-\alpha^N)\frac{p'(\alpha)}{\alpha^{N-1}}
 &=\int_\alpha^\beta g(x)\big((\beta/x)^N-1\big)\,dx>0,\\
(\beta^N-\alpha^N)\frac{p'(\beta)}{\beta^{N-1}}
 &=-\int_\alpha^\beta g(x)\big(1-(\alpha/x)^N\big)\,dx>0.
\end{aligned}
$$

The endpoint identities prove strict reduction at both $t$ and $1/t$. This covers every positive nonneutral fitness and completes the theorem.
