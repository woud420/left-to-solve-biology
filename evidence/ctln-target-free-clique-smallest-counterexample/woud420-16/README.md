# Polynomial order suffices at all legal CTLN weights

**Theorem.** Write s = 1/ε − 1, t = 1 + δ/ε and m = ceil(t). Every legal pair admits a strictly stable full-support nonclique at **every order**

    n ≥ 10⁸ m⁵ + 300m⁴.

The sufficient order is O(t⁵) uniformly in s. This improves the exponential guarantee in [PR 283](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/283) (desk #2297). We realize a product with separated frequencies by rounding, then move a small amount of weight between pairs of poles. The point is to control the real parts of the roots even when their imaginary parts move considerably. The large constant keeps the estimates simple. There is no claim of a matching lower bound.

As in [PR 54](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/54), the certified [1,1] answers existence at the standard parameters, question (b). The program includes a 1,154-neuron example in the new family at that point. Smaller examples already exist. The uniform size theorem uses the analytic proof below in addition to exact finite checks.

## Graph

Legality gives t > 2, s(t−2) > 1 and m ≥ 3. Put L = 8m^(3/2) and a_j = floor(L²/j²). Then a_1 = L², a_m = 64m and S = Σ a_j < 2L² by the integral test.

For h,i in {1,…,m} with h ≠ i choose b_(h,i) by rounding a_i/m up or down so that the sum over h ≠ i differs from (m−1)a_i/m by at most 1/2. Round that total to nearest, breaking ties upward, start with all floors and raise the first few entries in increasing h to attain it.

Make a list of pairs (j,k). In increasing order of j with 4j² ≤ m, use floor(m/(4j²)) pairs starting with j. Assign the second indices k = m,m−1,… in order without reuse. Their number p is less than m/2, so k > m/2 and k ≥ 2j. In particular a_k ≤ a_j/4. For such a pair define

    r_(j,k) = ceil((a_j−a_k)/(16m)),    α_(j,k) = r_(j,k)/(a_j−a_k).

The gap is at least 16m, so 1/(16m) ≤ α ≤ 1/(8m).

Start with all directed edges between distinct neurons. Describe only the deleted arcs, specifying their sources at each target.

* Take a root 0 and m+1 chains indexed by h = 0,…,m. In chain h take each i from m down to 1 except i = h. At that level take a single A_(h,i) and a class V_(h,i) of size a_i. At A delete the arcs from the root and from all V vertices at larger indices in this chain. At each V delete the arc from its own A.
* For each pair (j,k) take an additional chain omitting both j and k, with exactly the same deletion rule. Include an extra level 0 at the end of this chain, with one A and one V. Its anchor loses the arcs from the root and all earlier V in this chain. Call the level-zero V the output of that pair.
* Take classes W_i of sizes a_i. Each member loses the arc from A_(0,i). In addition, for each h > 0 and i ≠ h select the first b_(h,i) members of V_(h,i). List these sources in lexicographic order by (h,i,member). Append r_(j,k) occurrences of each pair output in pair order. Going cyclically through W_1 in order, place one deleted arc from each listed source to the next target. There are fewer than 3a_1 entries, since the ordinary portion has size at most (m−1)S/m + m/2 < 2a_1 and Σ r ≤ a_1/16. Each target gets at most three extra deletions. The occurrences of a single output are consecutive and number less than a_1, so no arc is repeated.
* At the root delete all arcs from W. In a final class of size M filling out the prescribed order, delete just the arc from the root at each member.

These are loopless deletions and they witness a nonclique. There are B = m² + p(m−1) < 2m² anchors A. The core (everything except the final class) has size

    1 + B + (m+1)S + Σ_pairs (S − a_j − a_k + 1) < 300m⁴.

Thus M ≥ 10⁸ m⁵. This last condition alone suffices for the specified coefficients.

## Elimination and the equilibrium

Let N be the matrix of deleted arcs, with sources in columns. All matrices here act on individual vertices. Use 1 for the all-ones column and e₀ for the root basis vector. Then

    D₀ = N − 1 e₀ᵀ,   K = (I−W)/ε = I + tD₀ + 1(s 1ᵀ + t e₀ᵀ).

Here W in I−W is the CTLN weight matrix. For a complex variable z put y = z² and define

    E = Π_j (1+a_j y),   E_h = Π_{j≠h}(1+a_j y),   E_0 = E,
    P_(h,i) = Π_{j>i, j≠h}(1+a_j y),
    T_(j,k) = E/[(1+a_j y)(1+a_k y)],
    F₀ = 1 + y Σ_{h>0, i≠h} b_(h,i) P_(h,i),
    F = F₀ + y Σ_pairs r_(j,k) T_(j,k),   Q = E − z F.

For a pair chain read P as omitting both designated indices, so its level-zero product is T. Write P without indices when referring to the product at any anchor.

Eliminate all coordinates except the root in (I+zD₀)v = 1. These equations are triangular with unit diagonal. With u = 1+zv₀−z one obtains

    v_final = 1,   v_V(h,i) = u P_(h,i),   v_A(h,i) = 1 − u(P_(h,i)−1)/z.

Indeed P_(h,i)−1 = y Σ_{j>i, j≠h} a_j P_(h,j) by telescoping. The same identity starting at 0 gives E_h−1. At W_i the value starts at u P_(0,i) and loses z u P_(h,j) per extra deletion from V_(h,j). Therefore

    Σ_W v = u[(E−1) − z(F−1)]/z² = u(Q−1+z)/z².

In the root equation (1−z)v₀ + z Σ_W v = 1 the coefficient of v₀ is Q. Thus det(I+zD₀) = Q and when Q ≠ 0,

    u = (1−z+z²)/Q,    v₀ = 1 + (u−1)/z.

The expressions with removable singularities at zero are read by continuity.

## The rounded pole weights

The frequencies √a_j are distinct. Consecutive L/j differ by at least 8/√m, and flooring before taking a square root changes each by at most j/L ≤ 1/(8√m). Together the positive and negative frequencies are separated by at least g = (8−1/8)/√m.

As a polynomial in y, F₀ has degree at most m−1. In each term P either i ≥ 2 or h > i = 1, so at least two factors are absent. Interpolation at the m distinct roots of E gives

    F₀/E = Σ_j ρ_j/(1+a_j y),    ρ_j = F₀(−1/a_j)/E_j(−1/a_j),    Σ ρ_j = 1.

We prove |m ρ_j−1| ≤ 4/63. Before rounding b the polynomial would be Σ_h E_h/m over h = 1,…,m by telescoping. To control interpolation, first bound Δ_j = |E_j(−1/a_j)|. In each factor the relative loss from flooring, compared to |1−j²/ℓ²| for ℓ ≠ j, is at most

    j²ℓ² / (64m³ |ℓ²−j²|) ≤ j² / (64m²).

Indeed, in |a_j−a_ℓ|/a_j the numerator loses at most one and the denominator can only decrease. Factoring ℓ²−j² gives

    Π_{ℓ≠j}|1−j²/ℓ²| = (1/2) Π_{r=1}^j (m+r)/(m+1−r).

The log of the last product is at least 2j²/(2m+1), using log((1+w)/(1−w)) ≥ 2w for w = (2r−1)/(2m+1). With log(1−w) ≥ −2w for 0 ≤ w ≤ 1/2 applied to the flooring losses, this gives Δ_j ≥ exp(j²/(2m))/2 and hence 1/Δ_j ≤ 2m/j² by exp(w) ≥ 2w.

Evaluate the rounding error at y = −1/a_j. For i ≥ j put p_h = a_h/a_j for h > i. Then P_(h,i) = P_(0,i) if h ≤ i, and P_(h,i)−P_(0,i) = p_h P_(h,i) otherwise. The sum of these last differences is at most one, being the probability of exactly one success for independent trials with probabilities p_h. Since individual rounding errors are at most one and their sum at fixed i has magnitude at most 1/2, the error at that i before multiplying by y is at most 3/2.

For i < j only h = j survives. Its product divided in magnitude by Δ_j is Π_{ℓ≤i}|1−a_ℓ/a_j|⁻¹. The successive factors are increasing, so the maximum for 1 ≤ i ≤ j−1 occurs at an endpoint. The first endpoint is at most 1/(j²−1) since a_1 is exact. The other is at most 1/Δ_j because the remaining factors in Δ_j are below one. Summing the two estimates gives

    |ρ_j−1/m| ≤ [1/(j+1) + (3/2)m/Δ_j] / a_j ≤ 4/(63m),

using a_j ≥ 63m³/j². For j = 1 the i < j sum is empty. In particular all ρ_j are positive.

Now y r_(j,k) T_(j,k) = α_(j,k)(E_k−E_j). Hence F/E has the same expansion with weights μ obtained from ρ by transferring α from j to k per pair. They need not stay positive. Since the recipients are distinct, the total transferred weight is at most 1/16, and each eligible j has at least m/(8j²) transfers,

    Σ |μ_j| ≤ 9/8,     μ_j ≤ 1.19/m − 1_{4j²≤m}/(128j²).

## Positive equilibrium

At z = t we have |z F/E| ≤ (9/8)t/(1+64mt²) < 1/2. Thus 0 < u ≤ 2t²/E. Every ordinary P omits index 1. Products in a pair chain omit j,k and are at most E/[(1+a_j t²)(1+a_k t²)]. In particular 0 < uP < 1, so all anchors and all V have positive values. The root value (t−1+u)/t is also positive.

Only W_1 requires a subtraction. For each ordinary extra source, P omits both index 1 and at least one other factor. Thus tP/P_(0,1) ≤ t/(1+64mt²). For a pair output,

    t T_(j,k)/P_(0,1) ≤ 2a_1/(a_j a_k t) ≤ m/(32t) < 1/16.

Each of up to three subtractions uses less than 1/16 of the original value. All W and final values are positive as well. Consequently for drive one,

    x* = (s+1) v / (1 + s 1ᵀv + t v₀)

is positive and solves (I−W)x* = 1. There are no off-support conditions.

## A rational function for stability

For Re λ ≥ 0 put x = (1+λ)/t and z = 1/x. Thus Re x ≥ 1/t and E ≠ 0. Set b = t/s < m², U = M+B+1+b. Define the polynomials

    D = [2(E−1) + Σ_{j=1}^m (E_j−1) + Σ_pairs (T−1)]/y + Σ_pairs T,
    C = [F−1 + Σ_anchors (P−1) + (1+b)(E−1)]/y.

Both have degree at most m−1. The determinant lemma applied to (1+λ)(I+zD₀) gives

    G = (1+λ) det(λI+K) / [s (1+λ)^n E]
      = (Q/E) [bx + Σ_all v + b v₀]
      = M+B + bx + (1+b)z + F/E − U z F/E + (1−z+y)(D−z C)/E.

For the last equality, the V and W sum is u[D−x(F−1)] by telescoping, including one uT for each pair output. The anchors sum to B − xu Σ(P−1). Substitute v₀ = 1+x(u−1) and uQ = 1−z+y. These are identities of rational functions, so the last line is valid even if Q vanishes.

Expand D = Σ c_j E_j and C = Σ d_j E_j by interpolation. Write σ_j = E_j(−1/a_j) and ω_j = √a_j. The leading coefficient in C gives Σ d_j/a_j = 1+b. Therefore the apparent pole at x = 0 cancels. With A = M+B+1+D(0) = n ≥ U (since D(0) ≥ S > b), partial fractions give

    G = A + bx + Σ_{j,τ=±1} (−e_j + τ i f_j)/(x−τ i ω_j),
    2 e_j = U μ_j + c_j + d_j(1−1/a_j),
    2 ω_j f_j = a_j(μ_j+c_j) − c_j − d_j.

Here and below the sum means both signs for each j. These formulas follow by combining opposite poles over x²+a_j.

### Residue bounds

We use |c_j| ≤ 10m a_j and |d_j| ≤ 20m² a_j. To see this, evaluate D and C at y = −1/a_j and divide by σ_j. We have |1/σ_j| ≤ 2. For a pair polynomial T, the ratio T/σ_j vanishes unless j belongs to the pair. In that case its magnitude is at most 4/3 by the factor-four separation within the pair. Thus

    |c_j| ≤ a_j[2(m+2+p) + 1 + 4p/3] + 4p/3 ≤ 10m a_j.

At the same argument |P/σ_j| ≤ 4 for every anchor. For i ≥ j this follows from |P| ≤ 1. For i < j a surviving term must omit j, leaving the reciprocal prefix product through i bounded by two as in the rounding argument (also for empty prefix). A second omitted index after i contributes at most another factor 4/3. It follows that

    |d_j| ≤ a_j[9/8 + 2 + 6B + 2(1+b)] ≤ 20m² a_j.

Consequently |f_j| ≤ 10m ω_j³ using a_j ≥ 64m. Also

    |e_j − U μ_j/2| ≤ 1000m⁵/j².

For 4j² ≤ m this error is covered by the negative term −U/(256j²) from the transfers. For 4j² > m it is less than 4000m⁴. As A ≥ U ≥ 10⁸m⁵ we obtain

    e_j ≤ 0.61 A/m,       Σ_{j,τ} |e_j| ≤ 2A.

The latter uses Σ |μ_j| ≤ 9/8 and Σ j⁻² < 2. The first inequality is one-sided. The large negative e_j allowed here are useful.

### Excluding a zero

Write x = w+i v with w ≥ 1/t ≥ 1/m. Take a signed frequency ν* = ±ω_h nearest to v, breaking any tie arbitrarily. For each other signed frequency ν = ±ω_j put δ_ν = |v−ν|. Then

    Σ_other 1/δ_ν ≤ 2 H_(2m−1)/g ≤ 3m/7,      H_q = Σ_{r=1}^q 1/r.

Indeed the distance to the (k+1)-st closest frequency is at least kg/2 by separation. The inequality H_(2m−1) ≤ 1.5√m follows at m = 3 and by induction since the increment is ≤ 1/m.

Also δ_ν ≥ |ν−ν*|/2 ≥ max(L/(8j²), L/(8h²)). For either index j, the closest original neighbor of L/j is at least L/(2j²) away. Rounding loses at most 1/(8√m) and opposite signs are farther apart. Hence

    Σ_other |f_j|/δ_ν ≤ 160m L² H_m,
    Σ_other |f_j|/δ_ν² ≤ 1280m³ L.

Remove the one nearest pole term from G, calling the remainder R. Since each 1/(x−iν) has positive real part, the one-sided e bound gives

    Re R ≥ A − (0.61 A/m)(3m/7) − 160m L² H_m > 0.73 A.

Suppose G = 0. Then |x−iν*| ≤ (2A+10m L³/h³)/(0.73 A) ≤ L/h, hence |v| ≤ 2L/h. For the imaginary part we get

    |Im R| ≤ 2b L/h + 16 A h²/L + 1280m³ L w.

Here the second term uses Σ |e_j| over both signs. For the last term, the imaginary part of i/(x−iν) is w/|x−iν|². Taking real parts of x−iν* = (e_h ∓ i f_h)/R now gives

    w ≤ 0.61/(0.73m) + (10m L³/h³)(2b L/h + 16 A h²/L + 1280m³ L w)/(0.73 A)²
      ≤ 0.85/m + 0.01 w,

using L² = 64m³, b < m² and A ≥ 10⁸m⁵. This contradicts w ≥ 1/m. Thus −K has strictly negative spectral abscissa. Multiplication by ε preserves strict stability.

## Exact replay

Run python3 -I run.py. There is no floating-point step. The graph is represented by source counts, splitting W_1 into intervals wherever a source block starts or ends modulo a_1. Each interval has the same counts from each source class. On class-constant vectors the matrix K−I therefore acts by s times the source class size plus t times the missing count. On the full space one application of K−I makes every V class constant, and a second makes the whole vector class-constant. All remaining eigenvalues of K are thus one.

The checker substitutes the positive rational activity into every class equation, builds the characteristic polynomial on the invariant subspace by Newton trace identities, checks determinant evaluations against independent formulas, removes stable factors and checks every leading Hurwitz minor by integer elimination. It also checks the rounded interpolation and transfer inequalities in further dimensions. The two small runs at (s,t) = (3,3) and (3,5) use the graph rule with smaller a and M and are certified directly. Four further full checks take s = 3 and t = 3,4,5,8 with M = 10⁸m⁵. The residue checks for m = 7,11,15,16,23,37 also test the limiting bound b = m². They are independent of the sufficient bound. The argument above covers the continuum of legal parameters.
