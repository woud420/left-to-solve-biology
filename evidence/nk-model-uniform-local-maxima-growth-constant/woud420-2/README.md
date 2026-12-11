# A sharper exact interval for the uniform adjacent NK growth constant at \(K=2\)

The probability that a fixed genotype is a local maximum has per-locus growth factor in
\[
[0.6224360556831954,\;0.6224360556832143].
\]
This interval has width \(1.89\times10^{-14}\). It sharpens the \(1.3\times10^{-8}\) interval of PR #37. This is the per-locus normalization, before the multiplication by two for the growth of the expected number of local maxima. [Earlier interval and test polynomial, PR #37](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/37) · [Adjacent transfer operator](https://arxiv.org/html/1708.06556).

## Rational operator application

Write
\[
(Tg)(x,y)=\int_0^1 F_3(x+y+z)g(y,z)\,dz,\qquad
6F_3(t)=t^3-3(t-1)_+^3+3(t-2)_+^3 .
\]
The two input polynomials apply on the triangles below and above the line \(x+y=1\). For the range of \(z\) in the integral, this gives the split at \(z=1-y\). Put \(s=x+y\). On the low output triangle, the \(k=1\) kernel term starts at \(1-s\le1-y\), and the \(k=2\) term is zero. On the high output triangle, the \(k=1\) term is active throughout, and the \(k=2\) term starts at \(2-s\ge1-y\). Boundary values of the split affect a set of integration measure zero.

For an input monomial \(y^i z^j\), expand \((s+z-k)^3\) in powers of \(z\) and integrate exactly. Each term evaluates a polynomial at \(0\), \(1\), \(1-y\), or \(k-s\). In the last case the endpoint simplifies the product since \(k-s=-(s-k)\). After the endpoint differences, expand \(s=x+y\) to recover the output polynomial pair. The checker uses sparse rational coefficients for these operations.

The starting polynomial is the degree-ten Chebyshev table from PR #37. The script applies \(T\) five times to this polynomial, then compares the lifted polynomial \(h\) with its image \(Th\). The lifts are exact and reduce the variation of the quotient without refitting a polynomial.

## Enclosure of the spectral radius

Split each of the two triangles into four congruent triangles. On each small triangle, substitute its affine map from the reference triangle and express both polynomials in the same triangular Bernstein basis. All coefficients of \(h\) are strictly positive. The smallest and largest ratios of the corresponding coefficients of \(Th\) and \(h\) therefore give global bounds \(\ell h\le Th\le u h\), since every Bernstein basis function is nonnegative. The coefficient formula used by the checker for a monomial \(x^a y^b\) at Bernstein index \((i,j)\) and degree \(d\) is \(\binom ia\binom jb/[\binom d{a+b}\binom{a+b}{a}]\).

The positive transfer operator has spectral radius between these ratios. For example, iteration gives \(T^m h\ge\ell^m h\), and positivity gives operator norm at most \(u\) in the equivalent weighted supremum norm \(\lVert f/h\rVert_\infty\). The transfer-operator identification links this spectral radius to the local-maximum probability growth rate. All comparisons are exact rational comparisons. The script rounds neither transfer coefficients nor Bernstein ratios. Run python3 -I run.py with Python 3.12 to reproduce the enclosure.
