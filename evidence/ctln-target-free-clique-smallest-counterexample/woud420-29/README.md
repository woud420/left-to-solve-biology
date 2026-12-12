# Exact small orders for equal activity and regular CTLN counterexamples

A **uniform** counterexample has all its positive activities equal. A **regular** counterexample has constant indegree and outdegree on the graph induced by the support, with both constants equal. We count vertices of the support. Taking the induced graph realizes the same minimum for the number of vertices in the whole network.

Put $t=1+\delta/\varepsilon$ and $s=1/\varepsilon-1$, so legality is $t>2$ and $s>1/(t-2)$. Write $u(t)$ and $r(t)$ for the least orders of uniform and regular counterexamples at the given ratio. The results apply to **every legal real** $s$.

**Theorem.** The first two possible uniform orders and first regular order have exact cutoffs. For the algebraic numbers $\alpha,\beta,\gamma$ defined below,

| Range | Minimum uniform order $u(t)$ |
|---|---:|
| $2<t<\alpha$ | $10$ |
| $\alpha\le t<\beta$ | $11$ |
| $t\ge\beta$ | at least $12$ |

| Range | Minimum regular order $r(t)$ |
|---|---:|
| $2<t<\gamma$ | $11$ |
| $t\ge\gamma$ | at least $12$ |

The right boundary of each existence range is excluded by strict stability. A stronger bound holds at standard weights and in a neighborhood on the larger-ratio side,
$$
 17\le u(t)\le r(t)\le 49,\qquad 3\le t\le18/5.
$$
The lower bound continues for every $t\ge3$. The 49-vertex example is a single regular nonclique for the entire legal range $2<t\le18/5$.

Define $T(C)=1/\max\{\Re z:C(z)=0\}$. Use the following descending coefficient lists, including the leading coefficient. Each rational bracket has width $10^{-8}$.

| Cutoff | Coefficients of $C$ with cutoff $T(C)$ | Bracket |
|---|---|---|
| $\alpha$ | $(1,-4,16,-35,61,-72,61,-34,12,-2)$ | $(2.18964505,2.18964506]$ |
| $\beta$ | $(1,-4,16,-36,68,-90,88,-60,28,-8,1)$ | $(2.43901176,2.43901177]$ |
| $\gamma$ | $(1,-4,16,-36,67,-89,88,-62,29,-8,1)$ | $(2.20705138,2.20705139]$ |

The interval $[1,1]$ in the certificate is for **part (b)** of the project question, existence at $(\varepsilon,\delta)=(1/4,1/2)$. Smaller unrestricted standard examples are known, including [PR #54](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/54) and [PR #138](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/138). The new lower bounds impose the indicated activity or degree condition. They leave open the precise standard minima within these classes and do not address the unrestricted five-vertex Lean question.

The uniform spectral reduction and balanced constructions build on [#3172, woud420-26](https://github.com/woud420/left-to-solve-biology/tree/a609cf5638d3a4830566e9e33890ea7fb41ff882/evidence/ctln-target-free-clique-smallest-counterexample/woud420-26), [#3282, woud420-27](https://github.com/woud420/left-to-solve-biology/tree/1076df576aa25fce000dda6e0f8dd8ce240b24fa/evidence/ctln-target-free-clique-smallest-counterexample/woud420-27) and [#3313, woud420-28](https://github.com/woud420/left-to-solve-biology/tree/90195496ea099dc51c30a4bf938aebfac90e4f42/evidence/ctln-target-free-clique-smallest-counterexample/woud420-28). The last of these gave an 80-vertex regular example with the same guaranteed ratio range using two vertices per site. Here one site carries two independent differences among three vertices. This allows a smaller realization of its quartic.

## Reduction

A clique support would have equal positive activities by subtracting its equations. An outside target then has strictly positive input equal to $\varepsilon$ times that common activity, impossible. So we may restrict to a nonclique support of size $n$. Normalize the drive to 1. Put $N_{ij}=1$ for $i\ne j$ and a missing arc $j\to i$, zero otherwise. With $J$ all ones,
$$
 I-W=\varepsilon(I+tN+sJ).
$$
Equal activities force a common row sum $d$ of $N$, and $d>0$ since the support is a nonclique. Conversely, given this row sum, the full-support equations have the uniform solution
$$
 x_i=\frac{1+s}{1+td+sn}.
$$
Under stability the linear system is nonsingular, so regularity also forces this activity. The uniform line contributes the positive eigenvalue $1+td+sn$ of $(I-W)/\varepsilon$. On the quotient by the line $J$ acts by zero.

Write
$$
 C(X)=\det(XI+N)/(X+d)=\sum_{j=0}^m c_j X^{m-j},\qquad m=n-1.
$$
This polynomial has integer coefficients since division by the monic factor is exact. Its roots are the negatives of the eigenvalues of $N$ on the quotient. We have $c_0=1$ and $c_1=-d$ from $\operatorname{tr}N=0$. Hence $\max\Re z\ge d/m>0$. Stability is equivalent to $t<T(C)$, independent of $s$.

For uniform examples one can pad to any larger order. Append a vertex reading any $d$ of the existing vertices in $N$, and put zeros in the new column. The row sum remains $d$ and $C$ gains a zero root. We use this only for lower bounds on uniform order.

## Exhaustive polynomial bounds

Choose an integer $\tau=2$ for all legal weights or $\tau=3$ for $t\ge3$. Every candidate must make
$$
 Q(X)=\tau^m C((X+1)/\tau)=\sum_{k=0}^m q_k X^{m-k},
 \quad q_k=\sum_{j=0}^k \binom{m-j}{k-j}\tau^j c_j
 \tag{1}
$$
strictly Hurwitz, meaning all roots have negative real part. In particular every coefficient must be positive, by multiplying the real linear and conjugate quadratic factors. Since $q_1=m-\tau d$, the loop on $d$ runs from 1 through $\lfloor(m-1)/\tau\rfloor$.

The program enumerates successive integer $c_k$ for $k\ge2$. In (1) the part with $j<k$ is already known, so positivity and an upper bound on $q_k$ give the whole integer range.

* For $k=2$, $\operatorname{tr}N^2=2(d^2-c_2)\ge0$ gives $c_2\le d^2$.
* For $k=3$, the second Hurwitz determinant gives $q_3<q_1q_2$.
* For $k\ge4$, write $r=k\bmod 2$, $j=\lfloor k/2\rfloor$ and $h=\lfloor(m-r)/2\rfloor$. The polynomial with descending coefficients $q_r,q_{r+2},\ldots,q_{r+2h}$ has only negative real roots, as proved below. Newton's inequalities for the coefficients divided by their binomial coefficients give
$$
 q_k\le\frac{(h-j+1)(j-1)q_{k-2}^2}{(h-j+2)j q_{k-4}}.
$$

For the power sums $s_k$ of the roots of $C$, Newton's identities yield $s_1=d$ and
$$
 s_k=-kc_k-\sum_{j=1}^{k-1}c_j s_{k-j}.
$$
We require $0\le d^k+(-1)^k s_k=\operatorname{tr}N^k\le nd^{k-1}$. From each vertex there are $d^{k-1}$ choices in the first $k-1$ steps of a closed walk on the row adjacency, followed by at most one return edge.

### A Hurwitz test on every prefix

Here is the justification for the additional test in `spectra`. It substantially reduces the number of intermediate coefficient choices.

Let $r=m\bmod 2$ and write $Q(x)=x^r E(x^2)+x^{1-r}O(x^2)$ using the even-index and odd-index coefficient lists, respectively. The roots of $E,O$ are strictly negative, simple and strictly alternating in increasing order, starting with a root of $E$. Indeed the continuous argument of $Q(iy)$ starting at 0 increases strictly to $m\pi/2$ as $y$ goes from 0 to infinity. Each root $\zeta$ contributes the positive derivative $-\Re\zeta/|iy-\zeta|^2$ and the limiting argument follows by pairing conjugates. The successive positive multiples of $\pi/2$ strictly below the limit therefore give exactly the required zeros of the real and imaginary parts. Reversing the order of $y$ to put $-y^2$ in increasing order starts with $E$ in either parity.

Conversely, for positive leading coefficients and these degrees, such negative alternating roots imply strict Hurwitz stability. Move the roots in order by linear interpolation to those of the corresponding pair from $(x+1)^m$ and interpolate the leading coefficients positively. The ordering persists, the total degree stays fixed and no imaginary-axis zero can occur, including at 0. Thus the number of roots in the right half-plane stays zero.

To test through index $k$, multiply $Q$ by $x^\eta$ for $\eta=(m-k)\bmod 2$. This keeps the descending coefficient list, appending a zero if needed. In the two alternating lists it appends the root 0 to the appropriate polynomial when $\eta=1$. The resulting polynomials still have strictly alternating nonpositive roots starting with $E$ in the new decomposition.

Differentiate both polynomials in their common variable $(m+\eta-k)/2$ times. Each simultaneous differentiation preserves strict alternation and starting order, and after one differentiation all roots are strictly negative. For a direct proof, let $E$ have degree $h$ and $O$ have degree $h-1$ or $h$. With positive leading coefficients, the residues of $O/E$ are nonzero and all of the same sign by alternation, positive for degree $h-1$ and negative for degree $h$. Its polynomial part is constant or zero. Consequently $E'O-EO'$ has that same strict sign on the real line. At the consecutive roots of $E'$ the signs of $E$ alternate, forcing a root of $O'$ between each consecutive pair. For equal degrees the largest root of $E'$ has $E<0$ and hence $O'<0$ there, giving the additional root of $O'$ to its right. Rolle's theorem gives strict negativity and simplicity, and this accounts for all roots. The case $h=1$ gives no roots after differentiation.

After the differentiation divide both lists by the factorial of its order. Recombining at degree $k$ gives the descending coefficients
$$
 \binom{\lfloor(m+\eta-j)/2\rfloor}{\lfloor(k-j)/2\rfloor}\,q_j,
 \qquad 0\le j\le k.
 \tag{2}
$$
They use only the prefix. The polynomial is strictly Hurwitz by the converse, since $\eta=1$ entails at least one differentiation. When $k=m$ this is the original test. Thus the pruning cannot reject a valid graph.

### Counts and the regular obstruction

The exact counts after this enumeration are

| $n$ | $\tau$ | Polynomials | Degrees $d$ surviving | After regular divisibility |
|---|---:|---:|---|---:|
| 10 | 2 | 51 | 4 | 3 |
| 11 | 2 | 474 | 4 | 34 |
| 16 | 3 | 0 | none | 0 |

All 51 polynomials at order 10 have nonzero constant term. Padding therefore excludes every smaller uniform order. The last row and padding exclude every uniform order up to 16 at $t\ge3$.

For regularity, $N-dI$ has zero row and column sums. Its adjugate is zero at rank below $n-1$, and otherwise both nullspaces are spanned by the all-ones vector so the adjugate is an integer multiple of $J$. Differentiating $\det(XI+N)$ at $X=-d$ gives the trace of this adjugate. Thus $n\mid C(-d)$ is necessary. The counts in the last column apply this test. They are only necessary conditions for realization.

At order 10 all three remaining regular possibilities have $\det(XI-N)$ beginning $X^{10}-29X^7+\cdots$. Thus $\operatorname{tr}N^2=0$ and $\operatorname{tr}N^3=87$. With no reciprocal arcs, four incoming and four outgoing arcs in $N$, each vertex has one other vertex to which it is unconnected in either direction. These pairs form a perfect matching. Label the matching $(0,1),(2,3),\ldots,(8,9)$.

The routine `orientations` fills rows of $N$ in order. For every earlier matching pair, positions against both vertices are the forced complements of entries already filled. Positions within one's own pair are zero. Among vertices in later pairs the routine takes all subsets needed to reach four ones. This generates all orientations with these row sums before the following symmetry reduction. After the first two rows, associate to each future vertex $j$ its signature $(N_{0j},N_{1j})$. Sort these signatures within each future pair, then sort the four resulting pairs lexicographically. Such a relabeling fixes 0 and 1 and preserves the matching. It preserves the characteristic polynomial, so retaining only already sorted choices covers every possible spectrum.

There are 124167 completions with this rule, including 23374 of cube trace 87. The trace is computed by summing $(N^2)_{ji}$ over positions with $N_{ij}=1$. For the latter completions we compute the entire characteristic polynomial by traces of powers. None matches any of the three necessary polynomials. This excludes regular order 10.

## Sharp witnesses

The following row masks specify $N$ with bit $j$ of row $i$ indicating a missing $j\to i$, starting at 0. The graph has every other off-diagonal arc.

| Cutoff | Row masks |
|---|---|
| $\alpha$ | 960, 792, 210, 101, 897, 23, 658, 554, 108, 300 |
| $\beta$ | 1824, 1665, 240, 291, 1155, 1794, 147, 553, 86, 92, 332 |
| $\gamma$ | 1856, 1808, 240, 519, 1601, 139, 1410, 27, 60, 228, 300 |

The rows each have four ones, and for the last graph so do the columns. The program takes the lists of 51, 474 and 34 polynomials respectively. At each rational lower bracket endpoint $l$ exactly one polynomial in that list has $T(C)>l$. The program checks that it comes from the indicated graph, prints its coefficients and checks $T(C)$ is at most the upper endpoint. Every competitor with a different polynomial has cutoff at most $l$. Thus these algebraic cutoffs are exact optima at the given orders. Together with the exclusions and strict monotonicity of the stability condition this proves the two tables.

## A regular graph at standard weights

The routine `regular49` specifies all missing arcs. Index seven blocks by $p$ modulo 7 and within a block use three sites of sizes $3,2,2$ numbered $j=0,1,2$. The site starts at vertex $7p+v'_j$, with $v'=(0,3,5)$. With $v=(0,1,3)$, a target site $(q,i)$ reads a source site $(p,j)$ exactly when entry $p+v_j-q-v_i\bmod 7$ of $(0,1,2,2,0,1,0)$ equals $j$. Here a read means each target vertex takes one missing source from that site. For $p=q$ the table `same` specifies the local source for each local target in order, indexed by $(i,j)$. Otherwise use a common local source for that read. For each source site separately choose the lexicographically first list of these common sources in increasing $(q,i)$ order giving every source vertex seven reads in total.

The program checks the construction succeeds, verifies both degrees, and computes the exact polynomial
$$
 \det(XI-N)=(X-7)X^{20}(X^4+X^3+4X^2+2X+2)^7.
$$
In particular, the vanishing quadratic trace means the missing arcs have no reciprocal pairs. For intuition, site-constant vectors are invariant. One step there produces values depending only on the class $q+v_i$, and the next sums the seven class values. The quotient has the four differences from the last vertex in each site, per block. Only same-block reads contribute on this quotient. In the order first difference of site 0, differences of sites 1 and 2, second difference of site 0, they give the signed matrix from #3313,
$$
 \begin{pmatrix}-1&1&1&1\\-1&0&-1&1\\-1&1&0&0\\-1&0&0&0\end{pmatrix}.
$$
The direct polynomial computation does not depend on this decomposition.

## Exact checks

Run `python3 -I run.py` with Python 3.12, standard library only, assertions enabled. All computed quantities use integers or exact rational numbers. For the small witnesses use $\varepsilon=1/10$, $t=l$ from the corresponding bracket and $\delta=(l-1)/10$. For order 49 use both $(1/4,1/2)$ and $(25/43,65/43)$, the latter giving $t=18/5$. Each graph uses drive 1 and full support, so there are no off-support inequalities.

For each pair `verify` checks legality, constructs the entire matrix $A=D(-I+W)$ with $D$ the common positive denominator, solves on the uniform line and substitutes exactly into every row. It checks positivity and uses Newton's identities on the full matrix to compute $\det(XI-A)$. Positive root scaling preserves the strict Hurwitz property. The code checks every leading Hurwitz determinant by fraction-free elimination with exact divisions. Stability ensures uniqueness of the solution on that support. The endpoint check for the 49-vertex graph gives its entire asserted stability range by the spectral reduction.

The enumeration and cutoff comparisons use the equivalent Routh first-column test. Initially the rows are the even-index and odd-index coefficient lists with zero padding. At each step the new row is the tail of the first row minus the ratio of leading entries times the tail of the second. The program scales this by the positive second pivot, removes a positive common divisor when possible and rejects any nonpositive pivot, including zero. Positive rescalings of rows do not change any subsequent signs. At rational $t=a/b$, the tested coefficient formula is (1) multiplied by $b^k$ at index $k$, corresponding to positive root scaling by $b$. No floating root calculations enter the certificate.
