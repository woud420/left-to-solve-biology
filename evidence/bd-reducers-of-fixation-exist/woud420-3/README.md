# A weighted complete-graph reducer at every order from 4 to 150

For each integer N in [4,150] the same explicit prescription produces a connected loopless weighted graph with strictly smaller uniform-initialization birth–death fixation probability than the well-mixed population, for **every** positive fitness r other than 1. The interval [1,1] means existence. For all larger orders the proof also covers sufficiently small nonzero deviations from neutrality and sufficiently large fitness. Those ranges may depend on N. The intermediate fitnesses above order 150 remain open for this family.

This extends the four-vertex example in [PR 17](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/17), the minimality and two-pair analysis of [PR 164](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/164), and the two-class computations of [PR 188](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/188), [PR 225](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/225) and [PR 224](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/224). The new conclusions are the consecutive orders, the common formula and the two all-order asymptotic comparisons.

## Graph and quotient

Put b = N−2 and split the vertices into a pair A and a class B of size b. Define

    P = b(b+1),   Q = 2(P−1),   V = b²−2.

Use weights Q² inside A, PQ on each cross edge and PV inside B. All are positive integers. At b=2 this agrees with PR 17 up to scaling and exchanging the two classes. For every b the identity Q+bP = 2Q+(b−1)V gives the same row normalization after dividing A-parent weights by Q and B-parent weights by P. Thus the four rates per ordered parent-target pair, up to common normalization, are Q for AA, P for AB, Q for BA and V for BB, times the fitness of the parent.

Permutations within classes preserve weights. For counts (i,j) of the two types of mutant, the unscaled jump rates in the two upward directions and the two downward directions are

    r X = r (2−i)(i+j) Q,          r U = r (b−j)(iP+jV),
      Y = i(N−i−j) Q,               D = j((2−i)P+(b−j)V).

These count opposite-type ordered pairs. Holding and the common total-fitness and degree factors cancel in every harmonic equation. The boundary values are zero at (0,0) and one at (2,b). For r>0 every transient state can reach absorption with positive probability, so the finite transient system is nonsingular.

## Exact rational functions

Let M be the transient matrix with exit rates on the diagonal, negative jump rates off the diagonal, and let h collect the rates directly to fixation. The program divides each row of [M,−h] by its integer coefficient gcd. Denote the resulting objects by the same letters. Let w have entries 2 and b on (1,0) and (0,1) and zero elsewhere. Put

    T = det M,
    S = det [ M   −h ]
            [ w    0 ].

The block determinant identity gives S/T = w M⁻¹ h, so Φ_G = S/(N T). The checker moves the last row to the top with the corresponding sign. It computes the coefficients of both polynomials, asserts nonnegativity and T(1)>0, and compares to r^(N−1)/(1+…+r^(N−1)). In every order

    N r^(N−1) T − (1+…+r^(N−1)) S = (r−1)² J(r)

with J nonzero and all coefficients nonnegative. Two exact synthetic divisions check the remainders. This proves strict reduction on both open intervals. Run python3 -I run.py --polynomials 20 to print the exact numerator and denominator for order 20, ascending by power, or substitute any certified order. The default run reconstructs them all.

### Banded determinant and integer packing

Rows use increasing j then increasing i, omitting both absorbing states. Every nonzero transient entry has column index within three of the row index. In the augmented determinant the inserted first row shifts subsequent row indices up by one. After processing row k (zero-based), a column strictly below k−2 in the first determinant or k−3 in the second cannot be filled later. We discard a prefix missing any such column.

The dynamic program records the set of columns used by a prefix. Appending column j creates as many new inversions as there are used columns greater than j, giving precisely the determinant sign. Summing for identical sets is valid because the suffix and all future inversion increments depend only on the set. This is a finite Leibniz sum with no approximation.

For speed the polynomial is evaluated once at an integer radix R. The product over rows of the sums of absolute coefficients bounds the sum of absolute coefficients of the determinant by expansion and the triangle inequality. The common cap uses all columns and an extra factor N to cover the inserted row. R is a power of 256 strictly larger than twice the cap. All intermediate computations are unbounded signed integer operations. Once the determinant is complete, adding R/2 to each digit through the matrix dimension gives coefficients in [0,R) without carries. Byte unpacking and subtracting R/2 therefore recovers every signed coefficient uniquely. The dimension bounds the degree because the entries are affine in r.

## Weak selection at every order

Let L be the neutral generator using the four rates X,U,Y,D above, and W the part with only X,U. The generator at fitness r is L+(r−1)W. Analyticity near 1 follows from the nonsingular finite system. In the expansion of the fixation function write the first three coefficients as f₀,f₁,f₂. Then

    f₀ = (P i+Q j)/(2P+bQ),
    L f₁ = −W f₀,          L f₂ = −W f₁.

The two correction terms vanish at both absorbing states. For uniform singleton placement, the constant and linear terms of the fixation probability equal 1/N and (N−1)/(2N), respectively. Define

    H = (b²+3b−2)(2b³+5b²−2)(2b⁵+11b⁴+10b³−10b²−8b+4).

The well-mixed minus graph fixation gap has quadratic coefficient

    b(b−1)²(b+2)(2b−1)(b²+2b−2) / (12 H).

This is positive for b≥3. Each factor of H has positive constant and nonnegative higher coefficients after substituting b=3+x. The well-mixed quadratic coefficient before subtraction is (N−1)(N−5)/(12N) by expansion at 1.

Here is the polynomial identity check for all b≥3. Multiply f₀,f₁,f₂ by the common positive factor 24b²(b+2)H. Use the eight nonconstant monomials in i,j of total degree at most three and i-degree at most two. The checker finds the scaled coefficients by exact rational elimination for b=6 through 30. Vanishing sixteenth forward differences on these 25 consecutive samples imply that the lists interpolate with degree at most 15 in b. Use those interpolants as candidate solutions everywhere.

For each i=0,1,2 the generator residuals have degree at most five in j and at most 18 in b, by the displayed rates. The six j-values 0 through 5 and 25 b-values suffice. At a boundary any polynomial value beyond the legal states has zero multiplier. The endpoint equations have b-degree at most 18, since evaluating at j=b adds at most three. For the average identities multiply by N times the common scale. The denominators cancel and the resulting degrees are at most 16. Hence the exact sample checks prove all identities. Uniqueness identifies the polynomial solutions with the true coefficients. At b=2 the direct all-fitness proof already applies.

## Large fitness at every order

For a singleton state s define a_s=(Y+D)/(X+U). Its extinction probability is a_s/r + O(r⁻²). For a two-mutant state z the leading coefficient at order r⁻² is

    c_z = [Y a_(z−e₁) + D a_(z−e₂)]/(X+U),

omitting zero-rate terms. The second-order coefficient for extinction from a singleton is then

    d_s = [X c_(s+e₁) + U c_(s+e₂)]/(X+U) − a_s².

These are the first-step equations on the jump chain. In the variable 1/r its transient matrix is analytic at zero and strictly upward there, so the inverse system is analytic. Extinction from k mutants starts at order at least k because each downward step contributes a factor 1/r. The well-mixed extinction probability is 1/r + O(r^(−N)) for these orders.

The mean of a_s is one. The mean of d_s, hence the leading gap coefficient at order r⁻², is

    2(b−1)²(b+2)²(b²+2b−2) /
    [b(b²+2b+2)(b³+3b²+2b−2)(2b³+3b²+b−2)].

This is positive for b≥3. For the two identities multiply by N, by the product of (X+U)² over the two singleton states and three two-mutant states, and by the formula's displayed denominator. Each rate has b-degree at most three, so these cleared identities have degree at most 41. The checker tests 61 distinct integers b from 3 through 63 by exact arithmetic.
