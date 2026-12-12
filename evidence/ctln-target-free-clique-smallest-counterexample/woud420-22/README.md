# Stable CTLN noncliques with order at most $(2+o(1))t^2$ uniformly in the weights

Put $t=1+\delta/\varepsilon$ and $s=1/\varepsilon-1$. Legal parameters have $t>2$ and $s>1/(t-2)$. Let $M(t)$ be the supremum over legal weights at that ratio of the minimum order of a stable counterexample to the target-free clique conjecture.

**Theorem.** For every $\epsilon>0$, all sufficiently large real $t$, and every integer $n\ge(2+\epsilon)t^2$, there is a loopless digraph on $n$ vertices with a strictly stable, uniform, full-support nonclique equilibrium for **every** legal choice of $s$ at that $t$. The same graph works simultaneously for all those weights.

This reduces the previous asymptotic upper coefficient from 100 to 2. Combined with the lower bound of [#2605, woud420-21](https://github.com/woud420/left-to-solve-biology/tree/9bd9de1ae18544e06cb62618f5a319aa7dbeb16f/evidence/ctln-target-free-clique-smallest-counterexample/woud420-21), this gives
$$
 \frac{57}{32}\le\liminf_{t\to\infty}\frac{M(t)}{t^2}
 \le\limsup_{t\to\infty}\frac{M(t)}{t^2}\le2 .
$$
The proof of the upper bound below is independent of the lower bound. The limit and an optimal coefficient remain open.

The path construction follows earlier work including [#2532, woud420-19](https://github.com/woud420/left-to-solve-biology/tree/bc8a68e3925d57f762b9bffcc2fb748f78fc7754/evidence/ctln-target-free-clique-smallest-counterexample/woud420-19), [#2549, woud420-20](https://github.com/woud420/left-to-solve-biology/tree/35ebced287a40f110a4f90611c74c5a9cfbafd75/evidence/ctln-target-free-clique-smallest-counterexample/woud420-20), and the Walecki decomposition in woud420-21. There are three new steps.

1. A fixed finite integer boundary on a long path brings the maximum real-part loss arbitrarily close to the average loss $1/m$ for paths of length $m$.
2. Two cyclic zero-one matrices have product $J-I$, realizing copies of the signed path on all but one dimension of each block.
3. A label construction arranges the block sums while using almost every vertex for these path modes. Extra sites implement the finite integer boundary by repeated copies of coordinates.

The interval $[1,1]$ certifies part (b), existence at the standard weights $(\varepsilon,\delta)=(1/4,1/2)$. The executable examples use a small specialization of the construction. Smaller standard examples were already known, including [PR #54](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/54) and [PR #138](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/138). This result concerns scaling with the weights. It makes no claim of a new standard minimum or a resolution of the five-vertex Lean question.

## CTLN reduction

Write $N_{ij}=1$ for a missing arc $j\to i$ with $i\ne j$, and zero otherwise. Let $J$ be the all-ones matrix. Then
$$
 \mathcal K=(I-W)/\varepsilon=I+tN+sJ .
$$
For $N$ of constant row sum $d>0$ the fixed point at drive 1 is
$$
 x^*=\frac{s+1}{1+td+sn}\mathbf1.
$$
Here we mean the exhibited full-support fixed point, directly verified by substitution. A different positive drive just scales it. Missing arcs witness a nonclique and there are no off-support inequalities. The uniform line contributes the positive eigenvalue $1+td+sn$ of $\mathcal K$. On the quotient $sJ$ vanishes. Thus for strict stability of $-\varepsilon\mathcal K$ it suffices that all remaining eigenvalues of $N$ have real part above $-1/t$.

## 1. A path with a finite integer boundary

Let
$$
 Q(w)=w^h+c_1w^{h-1}+\cdots+c_h
$$
be monic with integer coefficients and $c_1=-1$. For $m>h$ let $D_m(Q)$ have entries $+1$ just above and $-1$ just below the diagonal, zero elsewhere, and **add** $c_j$ in position $(1,j)$ for $1\le j\le h$. Its trace is $-1$. We will arrange that for any $\delta_0>0$ one fixed $Q$ gives
$$
 \max_{\det(xI+D_m(Q))=0}\Re x<\frac{1+\delta_0}{m}
 \quad\text{for all sufficiently large }m.
 \tag{1}
$$
The average real part is exactly $1/m$.

Write $F_0=1$, $F_1=x$, $F_j=xF_{j-1}+F_{j-2}$. These are the determinants for the unmodified paths. Expansion in the first row gives
$$
 \det(xI+D_m(Q))=\sum_{j=0}^h c_j F_{m-j},\qquad c_0=1 .
$$
Indeed the cofactor in column $j$ equals $F_{m-j}$ since the $j-1$ subdiagonal entries $-1$ cancel the cofactor sign. For $\Re x>0$ take $x=w-w^{-1}$ with $w=\exp(a+\mathrm i\theta)$, $a>0$, $\cos\theta>0$. This is possible since the two roots have product $-1$ and neither has modulus 1. Then
$$
 F_j=\frac{w^{j+1}-(-1/w)^{j+1}}{w+1/w}.
$$
At a zero of the modified determinant,
$$
 w^{m+1-h} Q(w)=(-1/w)^{m+1-h}Q(-1/w).
 \tag{2}
$$

Suppose $Q$ has no zeros on the unit circle or in $\{|w|\ge1,\ \Re w\ge0\}$. Put
$$
 L(Q)=\max_{-\pi/2\le\theta\le\pi/2}
 \cos\theta\log\frac{|Q(-\exp(-\mathrm i\theta))|}
 {|Q(\exp(\mathrm i\theta))|}.
$$
Then
$$
 \limsup_{m\to\infty} m\max_{\det(xI+D_m(Q))=0}\Re x\le L(Q).
 \tag{3}
$$
Indeed $|Q(-1/w)/Q(w)|$ is bounded on that exterior half-plane region by continuity and decay at infinity. Equation (2) gives $a=O(1/m)$. The logarithm of the modulus ratio at $w$ therefore differs from its boundary value by $o(1)$ uniformly, as neither boundary value vanishes. Now $2(m+1-h)a$ equals this logarithm and $\Re x=2\cos\theta\sinh a$. This proves (3).

### Approximating the best possible loss

First use a rational polynomial
$$
 P(w)=(w^2-w/k+\eta)^k,
 \qquad 0<\eta<1\ \text{rational},\quad k\in\mathbb N .
$$
For large $k$ the zeros have modulus $\sqrt\eta$. The polynomial has degree $r=2k$ and coefficient $-1$ at degree $r-1$. On $|w|=1$, put $v=w/(w^2+\eta)$. By real coefficients the logarithm in $L(P)$ is
$$
 k\log\left|\frac{1+v/k}{1-v/k}\right|
 \longrightarrow 2\Re v
$$
uniformly since $|v|\le1/(1-\eta)$. With $c=\cos\theta$, the limiting expression after multiplication by $c$ is
$$
 \frac{2(1+\eta)c^2}{(1-\eta)^2+4\eta c^2}
 \le\frac{2}{1+\eta}.
$$
Taking $\eta$ near 1 and then a sufficiently large $k\ge2$ gives $L(P)<1+\delta_0/2$.

We realize this limit with integer coefficients while preserving the exterior zero exclusion. Write $P=w^r-w^{r-1}+p_2w^{r-2}+p_3w^{r-3}+\cdots$. Fix an integer $b$ such that $p_2+b+p_3>0$. Take $M$ tending to infinity through positive integer multiples of a common denominator of the coefficients of $P$. Set
$$
 Q_M(w)=w^{r+2}-w^{r+1}+M P(w)-b w^{r-1}.
$$
This is monic integral, with second coefficient $-1$. Since $Q_M/M\to P$ uniformly on the unit circle, Rouché's theorem gives exactly $r$ roots inside and none on it for large $M$, and $L(Q_M)\to L(P)$.

The remaining two roots lie strictly in the left half-plane. To see this set $z=\pm\mathrm i\sqrt M$, $\xi=1/z$, $w=zu$. Divide the equation by $w^r z^2$ near $u=1$. It becomes
$$
 u^2-1+\xi(1/u-u)-p_2\xi^2/u^2
 -\xi^3(b/u+p_3/u^3)+O(\xi^4)=0 .
$$
The equation is analytic near $(u,\xi)=(1,0)$ with derivative 2 in $u$. Expanding the implicit solution gives
$$
 w=z+\frac{p_2}{2z}+\frac{p_2+b+p_3}{2z^2}+O(|z|^{-3}).
$$
The first two terms are imaginary and the third is strictly negative real, as required. Fixing $M$ sufficiently large proves (1) by (3), with $h=r+2$. All boundary data now stay fixed as $m$ grows.

## 2. A cyclic block construction

Fix an integer $q\ge2$, and put $k_0=q^2+1$. Each site in our construction will consist of $k_0$ vertices. Use the cyclic shift $R$ of order $k_0$ and the two zero-one matrices
$$
 A=\sum_{i=0}^{q-1}R^i,\qquad B=\sum_{j=0}^{q-1}R^{qj+1}.
$$
Both have row sum $q$. The sums of the exponents run through $1,\ldots,q^2$ exactly once, so
$$
 AB=BA=J-I.
$$
On the $q^2$-dimensional quotient of the site by its uniform line, the induced matrices $\bar A,\bar B$ therefore satisfy $\bar A\bar B=-I$.

Each site-to-site block of $N$ will have constant row sum, making vectors constant on each site an invariant subspace. Write $T$ for the matrix of those block row sums. The quotient is the direct sum of the site quotients. The available blocks and actions are as follows.

| Block | Row sum | Quotient action |
|---|---:|---|
| $I$ | $1$ | $I$ |
| $J-I$ | $q^2$ | $-I$ |
| $A,B$ | $q$ | $\bar A,\bar B$ respectively |
| Identical rows with $w$ ones | $0\le w\le q^2$ | $0$ |

We design $T$ to have just one nonzero eigenvalue $d$, simple, with constant row sum $d$. On the quotient we specify some blocks from the first three rows of the table. All others use the last row. We will ensure that every positive diagonal entry of $T$ uses $J-I$, so the graph has no missing-matrix loops.

### Realizing the signed path in the quotient

Let $C$ be the $h$-by-$h$ leading submatrix of $D_m(Q)$, independent of $m>h$. It has just one nonzero diagonal entry $C_{11}=-1$. We describe one copy of the following arrangement.

* For each $C_{ij}\ne0$ create $|C_{ij}|$ sites representing coordinate $j$ and intended for use in row $i$. Also create one site representing $h$ for use at the beginning of the remaining path. These are called copies. Every coordinate has at least one copy, by the subdiagonal and the extra site.
* Append $m-h$ ordinary path sites. Every site representing $i$ receives exactly the specified copies for row $i$, using $I$ for positive entries and $J-I$ for negative entries. Every copy of $h$ also receives the first ordinary path site through $A$. The first ordinary path site receives the extra copy of $h$ through $B$.
* Along the ordinary path put $A$ in each forward block (row earlier, column later) and $B$ in the reverse. Use the last row of the table for all unspecified pairs.

Rows representing the same coordinate have identical quotient action. Thus the image lies in the space of equal copies, with any unused sites zero. On this space the first $h$ coordinates have action $C\otimes I$. Along the remaining path, beginning with the link from $h$ to $h+1$, change basis at position $h+j$ by $\bar A^{-j}$. The forward action becomes $I$ and the reverse becomes $-I$. Hence the restriction is similar to $q^2$ copies of $D_m(Q)$, and the further quotient contributes only zero eigenvalues.

## 3. Arranging the block sums

We give a construction for every sufficiently large even integer $b_0$. Only $b_0$ grows in this section. Fix an integer $a\ge1$ at least as large as every $|C_{ij}|$. We will have $a b_0$ copies of the preceding path arrangement.

### Labels and their aggregate counts

Take $b_0$ classes indexed modulo $b_0$. Each class has $a(q-1)$ ordinary labels and $a q$ special labels. Put $v_i=q$ for an ordinary label and $v_i=1$ for a special label. Give label $i$ exactly $v_i a b_0/2$ sites. This gives
$$
 d=a q^2 b_0,\qquad
 \#\text{sites}=\frac{a^2 q^2 b_0^2}{2},\qquad
 n_0=\frac{(q^2+1)a^2 q^2 b_0^2}{2}.
 \tag{4}
$$

For each target site $u$ choose integers $0\le w_{u,j}\le q^2$ indexed by source labels $j$. Set $T_{u,y}=w_{u,j}$ for every site $y$ of label $j$. We require
$$
 \sum_j v_j w_{u,j}=2q^2 .
 \tag{5}
$$
This gives row sum $d$. For each pair of classes $I,J$ choose nonnegative integers $k_{I,j}$ for $j\in J$ with
$$
 \sum_{j\in J} v_j k_{I,j}=a q^2 .
 \tag{6}
$$
Prescribe aggregate counts
$$
 P_{ij}=\sum_{u\text{ of label }i}w_{u,j}=v_i k_{I,j}\qquad(i\in I).
 \tag{7}
$$
Then $T$ and $P$ have the same nonzero spectrum with multiplicities. They are the two orders of multiplication of the site-by-label weight matrix and the label-by-site membership matrix. The image of $P$ lies in the space of vectors of the form $f_i=v_i z_I$. On that space the new class coordinates are all $a q^2\sum_J z_J$ by (6). This proves the required spectral property.

The default for different classes is $k_{I,j}=1$. Within a class, designate $a$ of its special labels as start labels, numbered $1,\ldots,a$. For the same-class pair put $k_{I,j}=q^2$ on those start labels and zero on all others in that class. Both rules satisfy (6). We will change a fixed finite set of class offsets between different classes.

### Positions for the copies

Each path arrangement is indexed by $(l,e)$, with $l$ a class and $1\le e\le a$. For this arrangement reserve the following labels, called roles for this description.

* For each $1\le i\le h$ reserve distinct special labels $S_{i,-}$ and $S_{i,+}$. All copies intended for row $i$ via negative entries receive label $S_{i,-}$, and those intended via positive entries receive $S_{i,+}$. The extra copy of $h$ receives a separate special label $S_*$. A role may be unused.
* Reserve ordinary labels $U_1,\ldots,U_{q-1}$ for the starts of $q-1$ lists of path sites specified below. The first ordinary path site has label $U_1$.

Assign a fixed integer offset $D_{e,R}$ to each role $R$ for each type $e$. The class of the role in arrangement $(l,e)$ is $l+D_{e,R}$. Use $D_{e,S_{1,-}}=0$ for every $e$. All other offsets are distinct numbers of the form $10\cdot3^j$, with $j$ a nonnegative integer. Within its class a special role uses start label number $e$. Within its class an ordinary role $U_i$ uses ordinary position $(e-1)(q-1)+i$ in a numbering starting at 1. In particular the site implementing the diagonal $-1$ has its own start label, exactly one such site for each designated start label across all arrangements.

Among these offsets, with 0 counted just once, all nonzero ordered differences are distinct and are multiples of 10. This follows by removing the exact power of 3 from a positive difference after dividing by 10. A difference involving 0 gives residual 1, while the others give $3^r-1$ with $r>0$. We take $b_0$ large enough that all these signed differences stay separated modulo $b_0$.

Each copy representing $j$ must read the label $S_{j,-}$ with weight $q^2$ if there are negative terms in row $j$, and $S_{j,+}$ with weight 1 if there are positive terms. For $j=h$ there is no positive term in row $h$ of $C$, and the copy must read $U_1$ with weight $q$ as well as its negative label. The first ordinary site must read $S_*$ with weight $q$. These prescriptions meet (5) or use less than its budget. The weight refers to a whole source label, but only the individual intended sites use the specified nonzero quotient actions. Every other block on the same label can use identical rows with that same weight.

The only request between identical roles is the diagonal $-1$ at the first coordinate. It consumes the entire diagonal allowance $P_{ii}=q^2$ for that start label. For any request between distinct roles, change the rule on its directed class pair $(I,J)$ by concentrating (6) on the requested source label $j$,
$$
 k_{I,j}=a q^2/v_j,\qquad k_{I,j'}=0\quad(j'\ne j,\ j'\in J).
 \tag{8}
$$
This is unambiguous. The directed difference of offsets identifies both roles and the type $e$ (a nonzero offset identifies its type even if paired with 0). The actual classes then identify $l$. For any fixed pair of such roles the repeated requests number at most $a$, because the receiving copy's intended row and sign are fixed by its own role, and its represented coordinate is fixed by the source role. The extra copy and the first ordinary site each occur once. Thus (7) has sufficient capacity. Special-to-special pairs have capacity $a q^2$, a special target and ordinary source have $a q$, and the reverse has $a q^3$.

### The ordinary paths

Let $L=a(q-1)b_0$ be the number of ordinary labels. Index them consecutively modulo $L$, in class order and then position order. Choose an integer $K$ larger than $a(q-1)$ times the largest absolute offset difference plus $3a(q-1)+2$. This is a fixed constant independent of $b_0$.

For each ordinary role with label $u$, take a list of sites with labels
$$
 u+\phi(j)-\phi(K)\pmod L,\qquad
 j=K,\ldots,L/2-1,\qquad
 \phi(j)=(-1)^j\lceil j/2\rceil .
$$
This is a translated segment of the Walecki order. The starting labels $u$ range over all ordinary labels exactly once by the position rule and translation in $l$. At each depth every ordinary label occurs once. The list length is $p_0=L/2-K$, so $p_0$ sites of each ordinary label are used. Each step from depth $j$ to $j+1$ has signed difference $\pm(j+1)$, with this sign the same for all lists. Thus for each distance from $K+1$ to $L/2-1$ all unordered label pairs at that circular distance occur exactly once as consecutive labels, since translation traverses all labels and the distance is below $L/2$.

In each arrangement concatenate the lists starting at $U_1,\ldots,U_{q-1}$ in order, taking the odd-numbered lists forward and the even-numbered lists backward. All links, both inside lists and between them, use the two cyclic blocks. The connectors between lists join either two starting labels or two ending labels. Passing from starts to ends translates both by the same amount. Hence up to orientation each connector from list $i$ to list $i+1$ has ordinary-label difference
$$
 a(q-1)(D_{e,U_{i+1}}-D_{e,U_i})+1.
$$
Its absolute value lies between 1 and $K$. These differences are distinct up to sign across connector types $(e,i)$ by separation of offsets. Within a type, translation in $l$ never repeats an unordered pair, since the distance is below $L/2$. The class difference of such a connector differs by at most 1 from the corresponding offset difference, accounting for a possible carry in the within-class position. Therefore it is nonzero and avoids all the exceptional differences from (8), which involve at least one special role. The longer links inside lists also avoid all exceptional and same-class pairs by the choice of $K$.

It follows that every ordered pair used between ordinary labels has the default capacity $P_{ij}=q$, and is requested at most once with weight $q$. No ordinary row asks twice for the same source label, since that would repeat an unordered pair. The first site of the concatenated path also has the previously reserved block from $S_*$. The path order including the boundary coordinates is
$$
 m=h+(q-1)(L/2-K).
 \tag{9}
$$

### Completing the rows

We detail why all remaining counts can be assigned with (5) and (7). For each target label $i$ the total budget agrees on both sides because
$$
 \sum_j v_j P_{ij}=v_i a q^2 b_0
 = (v_i a b_0/2)\,2q^2 .
$$
Each special label has only a bounded number of prescribed sites, since the number of roles and their multiplicities are fixed, and for each role and type a given class determines $l$. Each ordinary label has $p_0$ prescribed sites, with at most two partially filled rows as every site internal to the concatenated path between two ordinary neighbors uses its full budget. The number of unassigned sites of either kind tends to infinity. In the ordinary case $q a b_0/2-p_0=a b_0/2+K$.

First complete the bounded number of partial rows for each target label. Use one unit of weight from each of as many distinct still unused special source labels as needed, avoiding the sources already specified for that row. This is possible since there are linearly many special source labels in default classes, each contributing at least one unit. Indeed each target class has only a bounded number of exceptional source classes, and only a bounded number of special source labels have been used at a given target label.

For the wholly unassigned rows, distribute all remaining ordinary-source units first. Each costs $q$ in (5), so fill $2q$ units per row, with at most one partly filled row. Even concentrating them on a single source respects $2q\le q^2$. Complete a partial row with special units from distinct labels as before. All remaining rows now require $2q^2$ special units each. Their number grows without bound since linearly many special units remained. The multiplicity of any given special source label is bounded independently of $b_0$ by (7) and (8). List the remaining units sorted by source and assign them cyclically to these rows. Each row receives exactly $2q^2$ units and eventually no label repeats in a row. This completes the allocation.

No completion puts a positive weight on a site's own label since the entire diagonal allowance of each label was already used. At a designated start the only same-site block with positive weight is $J-I$. Thus filling all unspecified blocks with identical rows, as in the table, gives a zero-one missing-arc matrix with zero diagonal. This proves the construction for all sufficiently large even $b_0$.

## 4. The asymptotic bound

The nonzero spectrum off the uniform line is exactly the nonzero spectrum of the paths, with multiplicities from the $a b_0$ arrangements and their $q^2$ quotient coordinates. All further eigenvalues are zero by the invariant-space reductions. Fix $\delta_0>0$, choose $Q$ from (1), and fix $q$. For large $t$ choose the least even $b_0$ with $m\ge(1+2\delta_0)t$ in (9). This tends to infinity and $m/t\to1+2\delta_0$. The path bound (1) ensures strict stability. By (4) and (9),
$$
 \frac{n_0}{t^2}\ \longrightarrow\
 \frac{2(q^2+1)q^2}{(q-1)^4}(1+2\delta_0)^2 .
$$
We can make this less than $2+\epsilon$ by taking $\delta_0$ small and $q$ large before letting $t$ grow.

For any larger order append zero columns and copy the first row to all new rows. This preserves row sums and the zero diagonal, and the triangular block structure adds only zero eigenvalues to $N$. The CTLN reduction still applies, which proves the theorem.

## Exact finite checks

Run `python3 -I run.py` using Python 3.12 with NumPy and assertions enabled. The interval is for standard-parameter existence. The asymptotic proof uses the limits above and is independent of these finite checks.

### A nontrivial boundary test

As a check of the signed-copy reduction the program uses $q=3$, $k=2$, $\eta=1/2$, $M=16$, $b=2$ in the polynomial construction. This gives
$$
 Q=[1,-1,16,-18,20,-8,4]
$$
in descending powers. It instantiates the quotient blocks on the 78 copies including the extra site and the 6 ordinary sites for $m=12$. It checks that the images have equal copies and verifies the full intertwining identity with $D_{12}(Q)\otimes I_9$ after the basis change. It checks stability of this path factor at $t=6$ by exact Hurwitz determinants. This is a test of the boundary component alone.

### Full standard-parameter graphs

For the actual CTLN witnesses use $q=2$, $a=1$, $Q(w)=w-1$, so $h=1$ and only a single start site is needed before each ordinary path. Its self-block is $J-I$. It acts also as the site supplying the first ordinary site. This finite specialization uses the exact path test below in place of (1).

Take $b_0=12$ or $16$. Each class $l$ modulo $b_0$ has an ordinary label $O_l$ and special labels $S_l,Z_l$, with $S_l$ designated as the start. Sites per label are $b_0,b_0/2,b_0/2$ respectively. Use the default and same-class rules of (6)–(7) except that target class $l$ puts the whole budget for source class $l+1$ on $O_{l+1}$, giving $k_{l,O_{l+1}}=2$. Start path $l$ at a site of label $S_l$ and take the ordinary labels
$$
 O_{l+2+\phi(j)},\qquad 1\le j\le b_0/2-1.
$$
Thus the first ordinary label is $O_{l+1}$, and the order including the start is $m=b_0/2$. The links use the cyclic blocks and there is just one list per path. The program assigns remaining counts and checks all resulting constraints directly, including (5)–(7), $T$ row sums, $P^3=dP^2$ and $\operatorname{tr}P=d$.

| $b_0$ | Vertices | Missing per row | Uniform activity at drive 1 |
|---:|---:|---:|---|
| 12 | 1440 | 48 | $4/4465$ |
| 16 | 2560 | 64 | $4/7873$ |
| 16 | 2561 with padding | 64 | $1/1969$ |

The program builds all entries of $N$. It checks the fixed-point equations, zero diagonal and binary entries. From the actual blocks it verifies the site-constant and quotient actions. Quotient representatives have last coordinate zero, so one subtracts the last row and keeps the first four rows and columns. It checks the changes of basis on every used block and vanishing of all other quotient blocks. Including padding when present, the resulting monic characteristic polynomial of the scaled Jacobian $-\mathcal K$ is
$$
 (\lambda+1+td+sn)(\lambda+1)^{n-1-4 b_0m}
 \det((1+\lambda)I_m+tD_m(Q))^{4 b_0}.
$$

Path factors are computed by the recurrence for $F_j$ with $x=(1+\lambda)/t$ and scaling by $t^m$, then checked independently by Newton identities from matrix powers. For each distinct factor the leading Hurwitz determinants are checked positive by fraction-free Bareiss elimination. By the Routh-Hurwitz criterion every root is strictly in the left half-plane. The complete polynomial is expanded by its logarithmic derivative and checked by evaluation at five integers.

The zero-one graph arrays and their signed differences fit in signed 8 bits. Degree sums, incidence products and basis operations use signed 64-bit integers. The label matrices have order at most 48 and entries at most 8, with products through the third power. The changes of basis use at most seven successive products of matrices of order at most 9 with entries of magnitude at most 1. Thus basis entries are bounded by $9^7$. The largest intertwining product sums fewer than 1000 entries bounded in magnitude by $20\cdot9^7$ each. All polynomial, trace and Hurwitz computations use unbounded Python integers. The legal weights and activities are checked as exact fractions. There are no numerical root tolerances.
