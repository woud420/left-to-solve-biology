# The uniform order of CTLN counterexamples is quadratic

Put $t=1+\delta/\varepsilon$, $s=1/\varepsilon-1$ and $b=t/s$. Legal weights correspond exactly to $t>2$ and $0<b<t(t-2)$.

**Theorem.** At every real $t>2$ and every integer $n\ge 32\lceil5t\rceil^2$, a single loopless digraph on $n$ vertices has a strictly stable uniform full-support equilibrium, supported on a nonclique, for **all** legal weights with that $t$.

For fixed $t$ let $M(t)$ be the supremum, over legal pairs at that ratio, of the minimum size of a counterexample. Then
$$
 1\le\liminf_{t\to\infty} M(t)/t^2
 \le\limsup_{t\to\infty} M(t)/t^2\le 800 .
$$
Moreover every full-support nonclique with uniform positive activity and strict stability has $n>1+(t-2)^2$ for every legal pair. These results settle the uniform growth exponent. They do not determine the optimal constant or the exact minimum at any fixed weights.

The new construction has a quadratic number of nonzero spectral modes, outside the intermediate-degree obstruction in [#2532, woud420-19](https://github.com/woud420/left-to-solve-biology/tree/bc8a68e3925d57f762b9bffcc2fb748f78fc7754/evidence/ctln-target-free-clique-smallest-counterexample/woud420-19). It improves the cubic upper bound there, following [#2513, woud420-18](https://github.com/woud420/left-to-solve-biology/tree/f1e9eb37990e7182c2853d637d107e06633d1a8f/evidence/ctln-target-free-clique-smallest-counterexample/woud420-18) and [#2395, woud420-16](https://github.com/woud420/left-to-solve-biology/tree/5723164d36115a7aad8eba7fb97c6001aa541299/evidence/ctln-target-free-clique-smallest-counterexample/woud420-16). The lower-bound method comes from [#2471, woud420-17](https://github.com/woud420/left-to-solve-biology/tree/c19ef4a3b7d428e4ab08d2cdabf434b42d682322/evidence/ctln-target-free-clique-smallest-counterexample/woud420-17). We include proofs of both bounds below. Other predecessors include [PR #281](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/281) and [PR #283](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/283).

The certified interval $[1,1]$ answers part (b), existence at $(\varepsilon,\delta)=(1/4,1/2)$ with drive 1. The program constructs and checks three explicit examples, including one at the stated sufficient order and one just above it. Smaller standard examples are known, including [PR #54](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/54). The new result concerns size across all legal weights.

## Reduction to a matrix with constant row sums

Write $N_{vw}=1$ if $v\ne w$ and the graph is missing $w\to v$, and zero otherwise. Use $J$ for the all-ones matrix and $\mathbf1$ for the all-ones column. The CTLN rule gives
$$
 K=(I-W)/\varepsilon=I+tN+sJ.
$$
Suppose $N$ has row sum $d>0$. The uniform vector
$$
 x^*=\frac{s+1}{1+td+sn}\mathbf1
$$
is strictly positive and solves $(I-W)x^*=\mathbf1$. There are no off-support inequalities. Missing arcs witness a nonclique. On the line spanned by $\mathbf1$, $K$ acts by $1+td+sn$. On the quotient by that line the term $sJ$ vanishes. Thus we only need to control the remaining eigenvalues of $N$ to make $-\varepsilon K$ strictly stable. This eliminates the dependence on $s$.

## A grid and its paths

Take a positive integer $m$, put $g=2m$, and index a matrix $T$ by ordered pairs in $(\mathbb Z/g\mathbb Z)^2$. The row at $(i,j)$ has a 1 in column $(k,l)$ exactly when $k=j$ or $k=j+1$. This auxiliary matrix can have diagonal ones. Each row sums to $2g$ and
$$
 T^2=4J.
$$
Indeed an intermediate vertex has two choices in each coordinate independently. The quotient by $\mathbf1$ is nilpotent, so $2g$ is the only nonzero eigenvalue and it is simple.

Partition the grid by the sum $u=i+j$ modulo $g$. Within such a fiber, index vertices by $i$. The two neighbors are the images under
$$
 i\longmapsto u-i,\qquad i\longmapsto u+1-i .
$$
Both maps are involutions, so these edges occur in both directions. Their composition gives a translation by 1, making the fiber connected. Exactly one map has two fixed points and the other has none, since $g$ is even. Removing the loops gives a path of $g$ vertices with the two looped vertices as endpoints. Split it in half and orient the indexing from each endpoint toward the middle. We now have $2g$ disjoint lists of $m$ vertices, covering the grid. A vertex has a diagonal entry 1 in $T$ exactly when it starts a list.

## Signed matrices and the loopless graph

Let $J_2$ be the two-by-two all-ones matrix and put
$$
 T_2=T\otimes J_2,\qquad
 H=\begin{pmatrix}1&1\\1&-1\end{pmatrix},\qquad H^2=2I_2 .
$$
On the doubled grid define a signed matrix $L$ in two-by-two blocks. For each list $(v_0,\ldots,v_{m-1})$ put $-I_2$ in block $(v_0,v_0)$, $H$ in each block $(v_j,v_{j+1})$, and $-H$ in the reverse blocks. Set other entries to zero. The path properties give $|L|\le T_2$ entrywise, and all nonzero diagonal entries of $T_2$ have $L_{aa}=-1$.

A core vertex is $(a,i,\sigma)$ where $a$ is a doubled-grid index and $i,\sigma\in\{0,1\}$. Thus the core size is $8g^2=32m^2$. For row $(a,i,\sigma)$ and column $(c,j,\tau)$ use the following complete rule for the missing-arc matrix.

| Condition | When the entry of $N$ is 1 |
|---|---|
| $(T_2)_{ac}=0$ | Never |
| $L_{ac}=1$ | $\tau=\sigma$ |
| $L_{ac}=-1$ | $\tau\ne\sigma$ |
| $(T_2)_{ac}=1$ and $L_{ac}=0$ | $j=0$, either value of $\tau$ |

The graph has all arcs between distinct vertices except the ones marked by $N$. No diagonal is marked, since a diagonal 1 in $T_2$ uses the rule $\tau\ne\sigma$. Each nonzero column in a row of $T_2$ produces exactly two marked entries. Thus $d=8g=16m$.

For any additional vertices put zeros in the new columns and copy the first core row into each new row. This preserves $d$, leaves the diagonal zero and appends only zero eigenvalues to $N$, by block triangularity.

## Spectrum of the core

Split the core vector space into vectors constant in $\sigma$ and those proportional to $(-1)^\sigma$. Both spaces are invariant.

* On vectors constant in $\sigma$, the image is constant in $i$, since the rule is independent of the target index $i$. On vectors constant in both indices the matrix acts by $2T_2$. This in turn maps into vectors constant within each doubled grid site and there acts by $4T$. Each successive restriction loses only zero eigenvalues. The sole nonzero eigenvalue on this side is $8g$, simple.
* On the second space the last row of the table cancels and the middle two rows act with opposite signs. The induced matrix is $L\otimes J_2$. It acts by $2L$ on vectors constant in $i$ and by zero on the complementary space.

On one list the matrix $L$ is similar to two copies of an integer tridiagonal matrix $D_m$. To see this, change basis at even positions (starting at 0) by $I_2$ and at odd positions by $H$. Each off-diagonal block becomes scalar because $H^2=2I_2$. The resulting $D_m$ has first diagonal entry $-1$ and all others zero. Row $j$ has right entry $\alpha_j$ and left entry $-\alpha_j$ whenever those entries exist, where $\alpha_j=2$ for even $j$ and 1 for odd $j$. In particular each off-diagonal product is $-2$.

Over the whole graph this gives
$$
 \det(\lambda I+K)
 =(\lambda+1+td+sn)(\lambda+1)^{n-1-8m^2}
       P_m(\lambda)^{8m},
 \qquad
 P_m(\lambda)=\det((\lambda+1)I_m+2tD_m).
$$
The count is $2g$ lists times two copies per list. The path matrices are invertible, as also follows from the recurrence below at $x=0$. Hence $N+J/b$ has $1+8m^2$ nonzero eigenvalues with multiplicities.

## Uniform stability of the path factor

For $\Re\lambda\ge0$ put $x=(1+\lambda)/(2t)$, so $\Re x\ge1/(2t)$. Let
$$
 F_0=1,\quad F_1=x,\quad F_j=x F_{j-1}+2F_{j-2}.
$$
Expanding the determinant of $xI+D_m$ gives
$$
 P_m(\lambda)=(2t)^m(F_m-F_{m-1}).
$$
Indeed the zero-diagonal path gives $F_m$, and subtracting 1 in its first diagonal position subtracts the complementary minor $F_{m-1}$.

Write $x=\sqrt2(w-w^{-1})$ with $|w|=e^a>1$. The roots of the quadratic in $w$ have product $-1$ and neither has modulus 1 since $\Re x>0$. Then
$$
 F_j=(\sqrt2)^j\frac{w^{j+1}-(-1/w)^{j+1}}{w+1/w}.
$$
In particular $F_m\ne0$ and
$$
 \left|\frac{F_{m-1}}{F_m}\right|
 \le \frac{1}{\sqrt2\, e^a}\frac{1+e^{-2ma}}{1-e^{-2(m+1)a}}
 < \frac{\coth(ma)}{\sqrt2}.
$$
The right side is below 1 exactly when $\sinh(ma)>1$.

Now $2\sqrt2\sinh a\ge\Re x\ge1/(2t)$. Put $v=1/(4\sqrt2\,t)$. Since $t>2$, $v^2<1/128$, and
$$
 a\ge\operatorname{arsinh}v\ge v-v^3/6.
$$
For the second inequality integrate $(1+u^2)^{-1/2}\ge1-u^2/2$. Thus when $m\ge5t$,
$$
 ma>\frac{5}{4\sqrt2}\frac{767}{768}=:y.
$$
The rational inequality $y^2(1+y^2/6+y^4/120)^2>1$ is checked in the program. The first three positive terms of the hyperbolic sine series therefore give $\sinh(ma)>1$. This proves that $P_m$ has no zero in the closed right half-plane. Taking $m=\lceil5t\rceil$ proves the upper bound, including every larger order through the extra vertices.

## Two lower bounds

A stable fixed point on any support can be studied on the induced graph. A clique support has uniform positive activity $c$. With support size $k$ the drive must equal $[1+(k-1)(1-\varepsilon)]c$. An outside vertex receiving every arc from the support would have input $\varepsilon c>0$, contradicting the off-support inequalities. Therefore any counterexample restricts to a full-support nonclique.

First suppose the activity is uniform. Then the fixed point equations force $N$ to have constant row sum $d>0$. Consider its $p$ nonzero eigenvalues $x_j+\mathrm i y_j$ with multiplicities, taking $x_1=d$. Their product has modulus at least 1 by the first nonzero coefficient from the low-degree end of the monic integer characteristic polynomial. Except for $d$, all have real parts above $-1/t$ by the quotient argument. Since $\operatorname{tr}N=0$, the positive and negative parts of the real parts both sum in magnitude to less than $(p-1)/t$. Indeed $p\ge2$ because $d>0$. Also $\operatorname{tr}(N^2)\ge0$ gives
$$
 \sum_j y_j^2\le\sum_j x_j^2< p(p-1)/t^2 ,
$$
using the square of the sum on the positive parts and bounding the negative squares individually. By arithmetic-geometric mean and Cauchy-Schwarz,
$$
 p\le\sum_j|x_j+\mathrm i y_j|
 \le\sum_j|x_j|+\sqrt{p\sum_j y_j^2}
 < [2(p-1)+p\sqrt{p-1}]/t.
$$
Hence $n\ge p>1+(t-2)^2$.

For the worst-case lower bound allow arbitrary positive activities. At each real $t>3$ take $b=\lceil t(t-3)\rceil$, so $b\sim t^2$ and $0<b<t(t-2)$. Suppose some sequence with $t\to\infty$ has full-support stable noncliques on $n\le(1-\eta)t^2$ vertices for fixed $\eta>0$.

Rescaling the positive equilibrium gives $(I+tN)v=\mathbf1$, since the right side before rescaling is constant and positive. A zero row forces $v_i=1$, precluding every nonzero entry in column $i$. After deleting these isolated vertices the remaining missing graph is nonempty and has an incoming arc at every vertex, hence contains a directed cycle. Consequently $A=N+J/b$ has Perron eigenvalue $\rho>1$ by strict entrywise comparison with $N$.

Here let $p$ count the nonzero eigenvalues of $A$, again written $x_j+\mathrm i y_j$. Set $z=n/b\le1-\eta/2$ for sufficiently large $t$. The trace is $z$ and $K=I+tA$ gives $x_j>-1/t$. Thus $p>\eta t/2$, as $\rho\le z+(p-1)/t$. The sum of the positive real parts is at most $z+p/t$. As before,
$$
 \sum_j |x_j|\le z+2p/t,\qquad
 \sum_j y_j^2\le\sum_j x_j^2\le(z+p/t)^2+p/t^2 .
$$
Every coefficient of $b\det(XI-A)$ is integral since a term selecting two columns from $J$ vanishes. Thus the nonzero eigenvalue product has modulus at least $1/b$. Applying the same two mean inequalities gives
$$
 b^{-1/p}\le z/p+2/t+
   \sqrt{(z+p/t)^2/p+1/t^2}.
$$
The left side tends to 1. The upper limit of the right side is at most $\sqrt{1-\eta}$ since $p\le n$, a contradiction. This proves the claimed lower limit for $M(t)$.

## Exact finite certificates

Run **python3 -I run.py** with Python 3.12 and NumPy. At $t=s=3$, the checker constructs all entries of $N$ for $m=14$ and 15 and also with one extra vertex at $m=15$. The three orders are 6,272, 7,200 and 7,201. The first uses a shorter path than the sufficient bound and passes the direct Hurwitz test. The program checks the legal weights, every row's fixed point equation over the rationals, the zero diagonal, binary entries, constant row sum and missing arcs. The support is the whole graph.

The checker verifies $T^2=4J$, the paths and their coverage. From the individual matrix entries it extracts the sum and difference actions on the last coordinate and checks the reductions to $2T_2$ and $L\otimes J_2$. On every list it checks the images of both basis columns at every consecutive site, including the boundary blocks and all entries outside the list. The checker constructs the path polynomial by
$$
 P_0=1,\qquad P_1=\lambda+1-2t,\qquad
 P_j=(\lambda+1)P_{j-1}+8t^2 P_{j-2}.
$$
It also constructs this polynomial independently by Newton identities from powers of $I+2tD_m$. It certifies all leading Hurwitz determinants of the factors by fraction-free elimination, whose successive positive pivots are the leading determinants. Since products have the combined root multisets of the factors, this proves strict stability.

The entire monic characteristic polynomial is expanded as well. For descending coefficients regard the lists as ascending powers in a reversed variable. If the reversed product is $P=\prod f_i^{a_i}$, use $AP'=BP$ where $A=\prod f_i$ and $B=\sum_i a_i f_i'\prod_{j\ne i} f_j$. Since $A(0)=1$, coefficient comparison recovers the next coefficient of $P$ by exact integer division. Evaluations at five integers are additional consistency checks.

All polynomial and determinant arithmetic uses unbounded Python integers. The signed 16-bit grid products sum at most 900 binary terms. The signed 8-bit arrays use only binary entries, their sums and differences, and two-column products with absolute entries bounded by 1 in each input and by 2 in each output. Degree sums use signed 64-bit integers with at most 7,201 terms. There are no floating-point computations.
