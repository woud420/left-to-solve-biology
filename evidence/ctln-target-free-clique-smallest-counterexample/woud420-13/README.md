# The seven-neuron CTLN census and the first transition to eight

For uniform positive input and legal weights, exactly **124 nonisomorphic seven-vertex noncliques** have a strictly positive, linearly stable full-support equilibrium for some pair of weights. The checker finds a rational example for each. The corresponding counts at orders five and six are zero and three. The final claim [6,6] is the global minimum in the problem. The census and the following parameter-dependent minima are additional results.

Write \(w=\delta/\varepsilon-1\) and \(r=w(1/\varepsilon-1)-1\). Legality is equivalent to \(w,r>0\). Let \(\omega\) be the positive root of \(1-2w-3w^2-w^3=0\), in (0.32471795724474, 0.32471795724475). The polynomial decreases strictly on the positive axis.

| Weight range | Minimum order of a counterexample |
| --- | --- |
| \(1/6\le w<\omega\), all \(r>0\) | 7 |
| \(\omega\le w\le 0.703\), all \(r>0\) | 8 |
| \(0.703\le w\le 0.75\), \(0.18\le r\le0.25\) | 8 |

For **every** \(w\ge\omega\), no counterexample has order at most seven. There is a seven-neuron example at **every** legal pair below that boundary, including pairs where a smaller example also works. The census is about the stated CTLN model. No biological or clinical inference follows.

## Reproduction and prior work

Run `python3 -I run.py` with NumPy 2.2.6. It generates the graphs from scratch, reports intermediate counts and emits a full list of the successful orbits with their exact weights. Each row is a bit mask. Bit j in row i indicates an absent arc from j to i. The diagonal is zero. The printed examples use input one and the full support.

[Geneson's example](https://arxiv.org/abs/2607.21396), [the five-neuron exclusion in PR 63](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/63) and [the six-neuron census and seven-neuron construction in PR 252](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/252) precede this result. The traversal adapts the fixed-weight search in [PR 138](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/138). The eight-neuron witness was reported in [desk note 1183](https://lefttosolve.com/api/desk/board?problem=ctln-target-free-clique-smallest-counterexample). The new step is to exclude *all* seven-neuron graphs above the cubic boundary while classifying the feasible ones over the whole legal quadrant.

## Reduction and graph cover

Restricting a fixed point to its support preserves the uniform drive and active Jacobian. A clique of size m gives equal positive activities \(x=1/(1+(m-1)(1-\varepsilon))\). An outside vertex receiving all m arcs has net input \(\varepsilon x>0\), which rules out that support. It is enough to examine noncliques with full support. A one-vertex graph is a clique.

Let N be the missing-arc matrix and J the all-ones matrix. Put \(\beta=2+w\), \(s=(1+r)/w\). The scaled negative Jacobian is
\[
K=(I-W)/\varepsilon=I+\beta N+sJ.
\]
Stability means that all eigenvalues of K have positive real part. The positive equilibrium equation implies \((I+\beta N)x=c\mathbf 1\) with \(c>0\), since every row of the left side is positive. A zero row of N forces \(x_i=c\), so its column must also vanish. Two rows of \(I+\beta N\) related by componentwise dominance with a strict entry cannot give equal dot products with positive x. The pair table applies exactly this obstruction when only one of the two mutual arcs is absent and the remaining row supports are nested.

If L counts the ones of N and b counts reciprocally missing pairs, the second characteristic coefficient of K is
\[
{n\choose 2}(1+2s)-\beta s L-\beta^2 b.
\]
It must be positive. Since \(\beta>2+1/s\), this forces \(0<L<{n\choose2}\) for a nonclique. The traversal covers each nonincreasing row-degree sequence in that range, puts isolates last, and forbids arcs incident to them.

Among labelings respecting these degrees consider the lexicographically largest tuple of numeric row masks. Two later vertices of equal degree with identical columns in all earlier rows can be exchanged. The current row must put its ones at the higher positions of each still-tied consecutive block. The cut mask separates adjacent degrees or columns already distinguished. For a transposition of the current vertex and an earlier equal-degree vertex, compare the two columns before the earlier row, then the earlier row against the swapped current row, then the two columns in the intervening rows. A larger exchanged prefix is impossible for the chosen representative. The first row also maximizes its counts in the degree blocks, starting at the block occupying the highest bits. Within each block its ones can be placed highest, since the row's own vertex is at index zero and has no loop. These comparisons retain a representative of every possible orbit. Surviving graphs are finally put in a canonical order by sorting on the two degrees and minimizing over every permutation within tied pairs of degrees.

## A one-variable necessary stability test

The Faddeev–LeVerrier recurrence gives the coefficients of \(D(t)=\det(I+tN)\) and \(Q(t)=\operatorname{adj}(I+tN)\mathbf1\). These are also the uniform-input Cramer numerators for K, since one can subtract the common s column using the replaced column. Stable K has positive determinant. A coordinate of \(Q(2+w)\) with every coefficient nonpositive rules out strict positivity.

For any stable K, the matrix
\[
I+2N+zJ=(2/\beta)K+(1-2/\beta)I,\qquad z=2s/\beta,
\]
is also positive stable. We allow every \(z>0\) for this necessary test. Write the coefficients of its characteristic polynomial in descending order as \(a_j+z b_j\), meaning the coefficients of \(\det(XI+I+2N+zJ)\). They are obtained from
\[
(1+X)^n D(2/(1+X)) + z(1+X)^{n-1}\mathbf1^T Q(2/(1+X)).
\]
Intersecting the strict linear inequalities gives a single open interval with endpoints l/d and h/e, possibly 1/0 at infinity. The substitution \(z=(l+ht)/(d+et)\), \(t>0\), and multiplication by \(d+et\) yield the coefficient vector U+tV.

At order seven both parity parts, as polynomials in \(X^2\) after removing X from the odd part, must be cubics with three distinct negative roots. Indeed the continuous argument of the monic stable polynomial at \(X=iy\) increases strictly from zero to \(7\pi/2\) for \(y>0\). Each factor contributes a positive derivative because its root lies in the left half-plane. The real and imaginary parts each vanish three times on the positive axis. This also gives the corresponding quadratic or cubic tests at smaller orders. A cubic with these roots and coefficients a,b,c,d has \(b^2>3ac\), \(c^2>3bd\) by the strict Newton inequalities, and positive discriminant. The fast filter checks the quadratic inequalities in t and the second Hurwitz determinant, rejecting only polynomials with all coefficients nonpositive.

For the survivors the checker builds each leading Hurwitz determinant by cofactor expansion. Entry (i,j) is coefficient \(2j+1-i\), using zero-based indices and zero outside the coefficient array. The last determinant is the constant coefficient times the previous determinant. All must be positive by Routh–Hurwitz. A box is discarded only when one necessary sign is impossible. An unresolved one-variable test always advances to the full test.

## Two-variable decision and the sharp boundary

Use the same rank-one identity with 2 replaced by \(2+w\), z by \((1+r)/w\), and multiply the characteristic polynomial by w. All the resulting coefficients, Cramer numerators and leading Hurwitz determinants are integer polynomials in w and r. The full test uses them jointly, adding the parity-root tests if necessary. To ask whether a polynomial is positive on the positive half-line, substitute \(t=x/(1-x)\) and clear the positive denominator. Its Bernstein coefficients are its original coefficients divided by the corresponding binomial coefficients. In two variables apply this to each variable. Common positive monomial factors may be removed. Midpoint de Casteljau subdivision uses integers scaled by positive powers of two.

A nonpositive upper bound for one required polynomial excludes a box. Otherwise the routine subdivides or finds an interior point where all the strict signs hold. Every such point is rechecked as an exact rational pair, including all principal determinants and all uniform-input Cramer numerators of every nonempty induced subsystem. The final search fails on any undecided case. In order seven, 77,059,330 traversal representatives reduce to 521 after the necessary tests and 373 after canonization. Exactly 124 admit witnesses.

For the three six-neuron graphs the shifted domain \(w=1/6+x\) is excluded by the same signs. Among the 124 graphs of order seven, 76 have a Cramer numerator divisible by \(1-2w-3w^2-w^3\) with a positive cofactor on the positive axis. The other 48 fail the joint sign test throughout \(w\ge0.3247\). Any stripped factor of x in an exclusion either stays positive or makes the required strict inequality fail at zero.

The graph with incoming missing masks (8,21,24,48,33,6,8) has its third Cramer numerator equal to \((5+4w+w^2)(1-2w-3w^2-w^3)\). All its other conditions hold through 0.32472 for every positive r. The eight-vertex graph (224,145,67,17,5,4,8,8) passes all tests on both eight-vertex ranges in the table. On a finite interval [a,b] the checker uses \((a+bt)/(1+t)\) and clears the denominator. It keeps both endpoint coefficients when positivity is needed on the closed interval, then uses strict Bernstein lower bounds with subdivision. These checks give the matching upper bounds, including the transition point itself.

## Arithmetic bounds

Each coefficient matrix at step j of the Faddeev recurrence consists of sums of at most \({n\choose j}\) signed j-minors, each of magnitude at most \(j!\) by the permutation formula. Through order seven the entries are bounded by 5,040. A product with N has partial sums at most 35,280 in absolute value, and its trace is at most 246,960. The products in binary32 and the conversion to integers are therefore exact. Division is integer division with its remainder checked. The univariate coefficient shifts and rank-one expansion in signed 32-bit arithmetic are bounded by \(246960\cdot 3^7<2^{31}\), by the binomial theorem. The code checks the coefficient magnitudes are at most 15,000 before the homogeneous test. Consequently the coordinates of U and V have magnitude at most \(2\cdot15000^2\). The largest comparison involves at most six times the square of that bound, below \(2^{63}\). Packed mask operations use unsigned bits. The column gathering multiplication extracts the high byte of a product modulo \(2^{64}\), with distinct input bits mapping to distinct positions in that byte.

The final small matrices, including the eight-neuron upper witness, use signed 64-bit integers with the same minor bound at most \(8!\) and products summed over at most eight terms. Polynomial signs, Hurwitz determinants, polynomial substitutions and rational witnesses use arbitrary-precision integers or exact fractions.
