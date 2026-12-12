# Balancing both degrees of stable CTLN noncliques at order $(2+o(1))t^2$

Write $t=1+\delta/\varepsilon$ and $s=1/\varepsilon-1$, so the legal range is $t>2,\ s>1/(t-2)$. Call a digraph regular here if every vertex has the same indegree and outdegree.

**Theorem.** For every $\epsilon>0$ and every sufficiently large real $t$, there is a regular digraph on at most $(2+\epsilon)t^2$ vertices with a uniform strictly stable full-support nonclique equilibrium simultaneously for all legal $s$ at that $t$. The digraph and its loopless complement are both strongly connected.

Thus if $m_{\rm reg}(t)$ is the minimum order with these simultaneous properties, then
$$
 \frac{57}{32}\le\liminf_{t\to\infty}\frac{m_{\rm reg}(t)}{t^2}
 \le\limsup_{t\to\infty}\frac{m_{\rm reg}(t)}{t^2}\le 2.
$$
The lower estimate follows from the uniform-activity result in [#2605, woud420-21](https://github.com/woud420/left-to-solve-biology/tree/9bd9de1ae18544e06cb62618f5a319aa7dbeb16f/evidence/ctln-target-free-clique-smallest-counterexample/woud420-21). The new upper estimate reduces the balanced coefficient of 50 from [#3172, woud420-26](https://github.com/woud420/left-to-solve-biology/tree/a609cf5638d3a4830566e9e33890ea7fb41ff882/evidence/ctln-target-free-clique-smallest-counterexample/woud420-26) to 2. Equal activities alone would already follow from a constant indegree. The outdegree constraint also ensures the zero-sum subspace is invariant.

The proof and the program build directly on [#2616, woud420-22](https://github.com/woud420/left-to-solve-biology/tree/7596f7f3f1ac7b80132ece49919d61ddc734c0eb/evidence/ctln-target-free-clique-smallest-counterexample/woud420-22). That construction attained coefficient 2 with a row constraint. We include its path estimate and label argument for completeness. The main changes here are two balancing steps. First we reserve extra class offsets to balance total degrees on the source labels. Then we route additional identity blocks from the active sites to unused sites to make a divisibility condition hold *separately for every source site*. These new blocks are triangular in the quotient action. Both steps fit inside the existing site counts. We only assert existence at some order within the bound, since arbitrary padding by appending zero columns would spoil the outdegrees.

The exact finite certificates below give the interval $[1,1]$ for part (b), existence at the standard parameters. Smaller standard counterexamples are known, including [PR #54](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/54) and [PR #138](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/138). This is a result about dependence on the weights and degree constraints. It makes no claim about the minimum at standard parameters or the five-vertex Lean question.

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

We design $T$ to have just one nonzero eigenvalue $d$, simple, with both row and column sums equal to $d$. On the quotient we specify some blocks from the first three rows of the table. After adding the correction blocks later, all remaining blocks use the last row. We will ensure that every positive diagonal entry of $T$ uses $J-I$, so the graph has no missing-matrix loops.

### Realizing the signed path in the quotient

Let $C$ be the $h$-by-$h$ leading submatrix of $D_m(Q)$, independent of $m>h$. It has just one nonzero diagonal entry $C_{11}=-1$. We describe one copy of the following arrangement.

* For each $C_{ij}\ne0$ create $|C_{ij}|$ sites representing coordinate $j$ and intended for use in row $i$. Also create one site representing $h$ for use at the beginning of the remaining path. These are called copies. Every coordinate has at least one copy, by the subdiagonal and the extra site.
* Append $m-h$ ordinary path sites. Every site representing $i$ receives exactly the specified copies for row $i$, using $I$ for positive entries and $J-I$ for negative entries. Every copy of $h$ also receives the first ordinary path site through $A$. The first ordinary path site receives the extra copy of $h$ through $B$.
* Along the ordinary path put $A$ in each forward block (row earlier, column later) and $B$ in the reverse. Use the last row of the table for all unspecified pairs.

Rows representing the same coordinate have identical quotient action. Thus the image lies in the space of equal copies, with any unused sites zero at this stage. On this space the first $h$ coordinates have action $C\otimes I$. Along the remaining path, beginning with the link from $h$ to $h+1$, change basis at position $h+j$ by $\bar A^{-j}$. The forward action becomes $I$ and the reverse becomes $-I$. Hence the restriction is similar to $q^2$ copies of $D_m(Q)$, and the further quotient contributes only zero eigenvalues.

## 3. Arranging the block sums

We give a construction for every sufficiently large even multiple $b_0$ of $k_0$. Only $b_0$ grows in this section. Fix an integer $a\ge1$ at least as large as every $|C_{ij}|$. We will have $a b_0$ copies of the preceding path arrangement.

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

The only request between identical roles is the diagonal $-1$ at the first coordinate. Among the copies of role $S_{1,-}$, only one represents coordinate 1. Its request consumes the entire diagonal allowance $P_{ii}=q^2$ for that start label. For any request between distinct roles, change the rule on its directed class pair $(I,J)$ by concentrating (6) on the requested source label $j$,
$$
 k_{I,j}=a q^2/v_j,\qquad k_{I,j'}=0\quad(j'\ne j,\ j'\in J).
 \tag{8}
$$
This is unambiguous. The directed difference of offsets identifies both roles and the type $e$ (a nonzero offset identifies its type even if paired with 0). The actual classes then identify $l$. For any fixed pair of such roles the repeated requests number at most $a$, because the receiving copy's intended row and sign are fixed by its own role, and its represented coordinate is fixed by the source role. The extra copy and the first ordinary site each occur once. Thus (7) has sufficient capacity. Special-to-special pairs have capacity $a q^2$, a special target and ordinary source have $a q$, and the reverse has $a q^3$.

### Balancing the aggregate column sums

All class offsets refer to source class minus target class. In addition to (6), we impose
$$
 \sum_I k_{I,j}=b_0\quad\text{for each source label }j.
 \tag{9}
$$
Then for any source site $y$ of label $j$, we have
$$
 \sum_u T_{u,y}=\sum_i P_{ij}
 =\sum_I k_{I,j}\sum_{i\in I}v_i
 =a q^2 b_0=d.
$$

The exceptional offsets used so far consist of zero and a finite list of nonzero differences. For a fixed source class $J$, let $c_j$ be the sum of $k_{I,j}-1$ over those offsets, for each $j\in J$. These integers are bounded independently of $b_0$, and (6) gives $\sum_{j\in J}v_j c_j=0$.

Choose a fixed positive integer $H$ larger than all the bounds for $|c_j|$. Reserve $H$ fresh positive offsets, each exceeding by at least 10 the largest absolute difference of any two role offsets. On these offsets we need total multiplicity $H-c_j$ of each $j$. Make $H$ bins of capacity $a q^2$, one for each offset. For every ordinary $j$ put $H-c_j$ items of size $q$ in the bins, filling them successively. The capacity is divisible by $q$, so this fits. Fill all remaining room with the required special-label items of size 1. The total size is exactly $H a q^2$ by the zero weighted sum. Taking $k_{I,j}$ to be the number assigned to its offset gives (6) and (9) together. Do this independently for every source class. The new offsets affect no prescribed pair.

Also reserve $q^2$ further positive offsets, larger than these $H$ offsets. Keep the default $k_{I,j}=1$ there. They will be used for the site corrections. All offsets chosen here are fixed as $b_0$ grows, and we take $b_0$ sufficiently large to separate the signed offsets cyclically.

### The ordinary paths

Let $L=a(q-1)b_0$ be the number of ordinary labels. Index them consecutively modulo $L$, in class order and then position order. Choose an integer $K$ larger than $a(q-1)$ times the largest absolute value among all role differences and all additional reserved offsets plus $3a(q-1)+2$. This is a fixed constant independent of $b_0$.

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
Its absolute value lies between 1 and $K$. These differences are distinct up to sign across connector types $(e,i)$ by separation of offsets. Within a type, translation in $l$ never repeats an unordered pair, since the distance is below $L/2$. The class difference of such a connector differs by at most 1 from the corresponding offset difference, accounting for a possible carry in the within-class position. Therefore it is nonzero and avoids all the exceptional differences from (8), which involve at least one special role. It also avoids the new reserved offsets by their larger size. The longer links inside lists also avoid all exceptional and same-class pairs by the choice of $K$.

It follows that every ordered pair used between ordinary labels has the default capacity $P_{ij}=q$, and is requested at most once with weight $q$. No ordinary row asks twice for the same source label, since that would repeat an unordered pair. The first site of the concatenated path also has the previously reserved block from $S_*$. The path order including the boundary coordinates is
$$
 m=h+(q-1)(L/2-K).
 \tag{10}
$$

### Divisibility on individual source sites

Now require $b_0$ to be an even multiple of $k_0=q^2+1$. Thus $k_0$ divides $d$. Call a site active in the path construction if it is a copy or an ordinary path site, including the extra copy of $h$. This vocabulary only describes the blocks. Every CTLN vertex will have positive equilibrium activity.

For each label $j$ in a source class $J$, reserve one separate target site for each of the $q^2$ further offsets chosen above, in the corresponding target class. Take the sites from a special label in that class, and use only sites outside all path arrangements. Make all such sites distinct. There are enough because each class needs only $q^2 a(2q-1)$ such sites, each special label has $a b_0/2$ sites, and only boundedly many in a given special label belong to the arrangements. Indeed for each of the finitely many types and roles a fixed class determines the translation $l$.

Give each of these target sites weight 1 on source label $j$. This fits the budget (5), using only $v_j\le q$. For a fixed target label $i$ and source label $j$ this uses at most one unit, available since the offset is a fresh default one with $P_{ij}=1$ for the special target label. No other prescription uses this pair. The role pairs use smaller absolute offsets and all ordinary path links avoiding them have ordinary target labels.

For a source site $y$ of label $j$, let $s_y$ be the sum of the block weights over target sites using that particular site $y$ through a prescribed path block $I,J-I,A$ or $B$. For each such block, column sums equal row sums. For $y$ outside the path arrangements, $s_y=0$. Choose
$$
 0\le r_y\le q^2,\qquad r_y\equiv-s_y\pmod{k_0}.
$$
In exactly $r_y$ of the $q^2$ reserved sites for label $j$ use block $I$ from site $y$. All remaining blocks in those weight-1 positions can have identical rows. A given reserved site may therefore use identity blocks from many individual source sites of its assigned label, still at weight 1 per site. The new quotient action goes only from active sites to sites outside the arrangements. Since the latter send zero in the quotient, the enlargement is block triangular and adds only zero eigenvalues.

### Completing the rows

We detail why all remaining counts can be assigned with (5) and (7). For each target label $i$ the total budget agrees on both sides because
$$
 \sum_j v_j P_{ij}=v_i a q^2 b_0
 = (v_i a b_0/2)\,2q^2 .
$$
Each special label has only boundedly many prescribed sites. This was shown above for path assignments, and the number of correction sites per class is bounded as well. Each ordinary label has $p_0$ prescribed sites, with at most two partially filled rows as every site internal to the concatenated path between two ordinary neighbors uses its full budget. The number of unassigned sites of either kind tends to infinity. In the ordinary case $q a b_0/2-p_0=a b_0/2+K$.

First complete the bounded number of partial rows for each target label. Use one unit of weight from each of as many distinct still unused special source labels as needed, avoiding the sources already specified for that row. This is possible since there are linearly many special source labels in default classes, each contributing at least one unit. Indeed each target class has only a bounded number of exceptional source classes, and only a bounded number of special source labels have been used at a given target label.

For the wholly unassigned rows, distribute all remaining ordinary-source units first. Each costs $q$ in (5), so fill $2q$ units per row, with at most one partly filled row. Even concentrating them on a single source respects $2q\le q^2$. Complete a partial row with special units from distinct labels as before. All remaining rows now require $2q^2$ special units each. Their number grows without bound since linearly many special units remained. The multiplicity of any given special source label is bounded independently of $b_0$ by (6) and (7). List the remaining units sorted by source and assign them cyclically to these rows. Each row receives exactly $2q^2$ units and eventually no label repeats in a row. This completes the allocation.

### Completing the individual blocks

All diagonal allowances were used already by the start blocks $J-I$. Thus every other same-site block vanishes. For each source site $y$, the already specified path and correction blocks contribute $s_y+r_y$ to *every* column of that site. By (9) the remaining row weights for this source site sum to $d-s_y-r_y$, a nonnegative multiple of $k_0$ by the correction step.

Cycle repeatedly through the $k_0$ column positions of $y$. For each remaining block of weight $w$, use the next $w$ positions in that cycle as the ones in each of its identical rows. Within a block these are distinct because $w\le q^2$. Every position is chosen $(d-s_y-r_y)/k_0$ times over the blocks and contributes $k_0$ ones at each choice. Hence every column sum of $N$ equals $d$, every row sum equals $d$, and $N$ is binary with zero diagonal. These last blocks have zero quotient action as required.

## 4. Size and stability

For fixed $Q,q,a$ and all sufficiently large allowed $b_0$, the nonzero spectrum off the uniform line consists of the nonzero spectrum of $D_m(Q)$ repeated $a b_0 q^2$ times. This follows by taking the quotient by the site-constant subspace, then the block triangular reduction for the correction sites and the equal-copy reduction. The site-constant matrix itself has just the one nonzero eigenvalue $d$, simple, by (6) and (7).

Fix $\delta_0>0$ and use $Q$ from (1). Choose the least positive multiple of $2k_0$ for $b_0$ giving $m\ge(1+2\delta_0)t$ in (10). As $t\to\infty$, this tends to infinity and $m/t\to1+2\delta_0$. Consequently (1) gives strict stability on the quotient, and (4) gives
$$
 \frac{n_0}{t^2}\ \longrightarrow\
 \frac{2(q^2+1)q^2}{(q-1)^4}(1+2\delta_0)^2 .
$$
Take $\delta_0$ small and $q$ large, both fixed before $t$ grows, to make the limit less than $2+\epsilon$.

In the missing graph the eigenvalue $d$ is simple even on the full space, since the maximum absolute row sum of $D_m(Q)$ is bounded independently of $t$. A directed graph with equal indegree and outdegree at each vertex has equal numbers of entering and leaving arcs across each cut. If it has more than one strongly connected component, a sink component therefore has no arcs at all across its cut. The two part indicators would give two independent eigenvectors for $d$ in the regular missing graph. This proves strong connectivity. The CTLN graph is also regular and has degree $n_0-1-d>n_0/2$ eventually, so such a cut would be impossible there as well.

## 5. Direct exact finite examples

Run `python3 -I run.py` with Python 3.12 and assertions enabled. The code uses just the standard library. It specializes the constructions to two finite graphs, verifying them independently of the asymptotic thresholds.

Use $q=2,\ a=1,\ Q(w)=w-1$ and one start site per path. In this specialization the start itself also supplies the first ordinary site, so no extra copy is needed. The path order is $m=b_0/2+1$. In class $l$ modulo $b_0$ use an ordinary label $O_l$, a start label $S_l$, and a special label $Z_l$. Their respective sizes in sites are $b_0,b_0/2,b_0/2$. With labels ordered $O,S,Z$, use the following $k_{I,j}$ triples for the source class at the indicated offset from the target class.

| Offset | Triple |
|---|---|
| $0$ | $(0,4,0)$ |
| $1$ | $(2,0,0)$ |
| $2,3$ | $(1,0,2)$ |
| All others | $(1,1,1)$ |

Start path $l$ at $S_l$ and continue with the ordinary labels $O_{l+1+\phi(j)}$ for $j=0,\ldots,b_0/2-1$. For source label $O_l$ reserve three correction sites at $Z_{l-i}$ for offsets $i=1,2,3$. For source label $S_l$ reserve four at $S_{l-i}$ for $i=4,5,6,7$. The prescribed weights fit the listed capacities. The counts $s_y$ are 6 at a start, 4 at an interior path site, and 2 at the last site, so the corrections require 4, 1 and 3 blocks respectively. The program greedily fills remaining weights and checks every constraint on the result.

| $b_0$ | $m$ | Vertices | Missing degrees | $(\varepsilon,\delta)$ | Uniform activity |
|---|---|---|---|---|---|
| 10 | 6 | 1,000 | 40 | $(1/4,1/2)$ | $4/3121$ |
| 20 | 11 | 4,000 | 80 | $(1/2,3/2)$ | $2/4321$ |

From explicit parent lists the program checks the two degree sums, the zero diagonal and all drive-one fixed point equations. It reconstructs the site weights and the quotient action by using representatives with last coordinate zero and subtracting the last row after the action. It verifies (5), (7), $P^3=dP^2$, $\operatorname{tr}P=d$ and the column sums. The matrix identities on $P$ also give a direct check that $d$ is simple there and the rest of the spectrum is zero. The quotient blocks outside the path action are checked to be zero or triangular corrections, and every path basis change is verified. Here the absolute row sum of the path matrix is at most 2, below $d$.

Thus the characteristic polynomial of $-\mathcal K$ for each finite example is exactly
$$
 (\lambda+1+td+sn)(\lambda+1)^{n-1-4b_0m}
 \det((1+\lambda)I_m+tD_m(Q))^{4b_0}.
$$
The program computes the path factor by recurrence and separately by the Newton identities on the path matrix. It expands the product using its logarithmic derivative, checks evaluations at five integers, and rescales to the rational monic characteristic polynomial of $-I+W=-\varepsilon\mathcal K$. Each distinct factor before the positive rescaling passes the exact Routh–Hurwitz test by strict positivity of all leading Hurwitz determinants, computed by fraction-free elimination. All arithmetic uses unbounded integers or exact fractions. Full support makes the off-support conditions vacuous, and positive missing degrees rule out a clique.
