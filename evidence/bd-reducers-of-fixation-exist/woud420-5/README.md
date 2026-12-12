# An unweighted Birth–death reducer on 32 vertices

**Yes, even for a simple unweighted graph.** Arrange four cliques of sizes **6, 10, 10, 6** along a path. Join each consecutive pair completely. Include no other edges and no loops. With uniform initialization by one mutant, this graph satisfies

    Φ_G(r) < Φ₀(r) = r³¹ / (1 + r + … + r³¹)

for all r > 0 except r = 1. At neutrality both probabilities are 1/32. The interval [1,1] means existence. The proof uses the exact rational function in circuit form and an integer Bernstein certificate on the original first-step equations.

Weighted reducers were already known on the project, including [PR 17](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/17), [PR 164](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/164), [PR 188](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/188) and [desk candidate 2226](https://github.com/woud420/left-to-solve-biology/tree/3066eda388470c5b39906327340b659592153b2c/evidence/bd-reducers-of-fixation-exist/woud420-3). The unweighted search in [candidate 2335](https://github.com/woud420/left-to-solve-biology/tree/e67f4c9f0f724adeba61071d96e912ed1756c79c/evidence/bd-reducers-of-fixation-exist/woud420-4) excluded orders through ten. Here we give an unweighted example and classify neutral tangencies for the entire symmetric four-clique path family. We also prove minimality and uniqueness through order 32 among graphs with at most four twin classes. The minimum over unrestricted unweighted graphs remains open here.

## Lumped chain

The inner vertices have degree 25 and the outer ones degree 15. Number the classes 3,0,1,2 from left to right, so their sizes in index order are 10,10,6,6. A configuration is recorded by the four mutant counts in index order. Permutations within classes and reflection preserve every transition and the absorbing boundary values. Thus each orbit has a common fixation probability. There are 5,927 transient count tuples and 3,001 orbits under reflection. The latter follows also by counting the 75 fixed transient tuples.

For each representative, the program takes the first indicated number of vertices in each class as mutants. It builds the actual adjacency lists and loops over all ordered reproducer-target pairs of opposite types, adding 75 divided by the reproducer degree to the count of the corresponding jump. The common total-fitness divisor, holding terms and common factor 75 cancel from the harmonic equations. A jump increasing the mutant count has the remaining factor r.

Let U,V be the upward and downward matrices between transient orbits before applying r. Write A,B for diagonal matrices of the corresponding row sums **including absorption**, h for the column of upward rates into fixation, and w for the vector of singleton multiplicities (sum 32). The vector F of fixation probabilities and its singleton average are

    L(r) = r A + B − r U − V,
    F(r) = L(r)⁻¹ r h,       Φ_G(r) = wᵀ F(r) / 32.

Each transient state has an increasing path to fixation and a decreasing path to extinction because the graph is connected. At positive fitness the jump chain therefore absorbs almost surely with finite expected time. Factoring out the positive exit diagonals leaves I minus its transient transition matrix. The geometric series proves invertibility and entrywise nonnegativity of the inverse. The determinant is positive, for instance by continuously scaling that transient matrix from zero.

## The rational function

The function rational(chain()) computes the exact quotient over the indeterminate r. Its return value specifies an arithmetic circuit using only nonnegative integer constants, r, addition, multiplication and division. This avoids expanding enormous common denominators. Wire numbers start at zero. Each initial pair (c,d) means c + d r. For each consecutive block (u,v,B) look up the values on the indicated wires, then append, in row-major order, the entries of

    B + u vᵀ / sum(v).

The final two wire indices give values W and Z. The answer is W/(W+Z). In the supplied order there are 20,779 initial wires and 3,001 elimination blocks. The final indices are 93,578,152 and 93,578,151.

For the justification, adjoin a source with rates w into the transient states and keep fixation and extinction as terminals. Eliminate a state i by substituting its outgoing weighted average at every predecessor. A path through i contributes the incoming rate times the outgoing rate divided by the sum of outgoing rates. These are precisely the block updates. Contributions from a vertex to itself can be discarded since they cancel from its equation. Incoming and outgoing neighbor sets are tracked separately. Connectivity to absorption survives elimination, so every divisor is positive for r > 0. Minimizing the size of the next update only chooses an evaluation order. The circuit uses no sampled fitnesses.

## Two polynomial systems

Write S(t) = 1+t+…+t³¹. Use the following changes of variable, with k the number of mutants at the given state.

| Range | Parameter | Scaled probability y | Matrix M(t) |
| --- | --- | --- | --- |
| r ≥ 1 | t = 1/r | S(t) F(r) | A+t B−U−t V |
| r ≤ 1 | t = r | S(t) t^(k−32) F(r) | t A+B−U−t V |

In both cases M(t)y = S(t)h. The high matrix is tL(1/t), the low matrix is L(t) conjugated by the positive diagonal with entries t^(k−32). Hence for 0 < t ≤ 1 both have nonnegative inverse. The desired strict inequality on 0 < t < 1 becomes **wᵀ y < 32** for both. This is why a polynomial upper bound on the scaled vector suffices.

## How the proof is checked

Seven closed intervals cover [0,1]. The consecutive endpoints are 0, 1/4, 1/2, 3/4, 7/8, 15/16, 31/32, 1. Each interval is [(l−1)/d,(l+1)/d] for integers l,d.

On each piece the program supplies a polynomial vector

    Y(t) = p(t) + ρ(t) Σ_{i=0}^24 q_i (dt−l)^i / 2^36,

with ρ = (1−t)² for low fitness and ρ = t²(1−t)² for high fitness. The q_i are integer vectors. The endpoint polynomial p has degree at most three with denominator 2,175. Its full coefficients in power order are computed by endpoints.

The verifier uses only the graph rates and these proposed coefficients. It substitutes

    D = d(1+x),    T = l−1 + (l+1)x,    t = T/D,    dt−l = d(x−1)/D.

It forms Z = 2175 · 2^36 D^30 Y(T/D) by integer polynomial products. Direct multiplication checks that every coefficient in every component of

    2175 · 2^36 D^31 (M(t)Y(t) − S(t)h)

is nonnegative. Write g(t) = 32 − wᵀY(t). Every coefficient of 2175 · 2^36 D^30 g(t) is nonnegative, at least one is positive, and the constant and degree-30 coefficients are strictly positive at internal left and right endpoints respectively. Thus M Y ≥ S h and g > 0 for each required t. These are Bernstein sign tests since x is the ratio of the distances to the two endpoints. In particular y ≤ Y componentwise, so the claimed strict comparison follows.

A stronger coefficient test compares 10g (low) or 210g (high) to 32ρ, after the same clearing. Since Φ_G/Φ₀ = wᵀy/32, the relative deficit 1 − Φ_G/Φ₀ is at least (1−r)²/10 for 0 < r < 1 and at least (r−1)²/(210 r⁴) for r > 1.

Equivalently this proves Bernstein positivity of the cleared **fixation gap numerator** without materializing its coefficients. Indeed

    det(M) (32 − wᵀy) = det(M) g + wᵀ adj(M) (M Y − S h).

The determinant and entries of the adjugate have nonnegative monomial coefficients in t. For the high system this follows by directed forest expansion with the two absorbing states combined into a sink. The determinant sums products for trees directed to that sink. For adj(M)_(i,j) sum forests rooted at the sink and j with i in the component of j. In the determinant, each transient row is a sum of rates times e_uᵀ−e_vᵀ for a jump u→v, with the sink vector zero. A directed cycle makes the selected rows dependent. A tree gives determinant one after ordering towards the root. For the adjugate entry replace row j by e_iᵀ. Again cycles give zero. A forest contributes one if i reaches j (subtract the path rows to reduce the row to e_jᵀ), and zero if it reaches the sink. The same argument holds for L(t). Diagonal conjugation for the low case changes adjugate entries only by monomials, and they remain polynomials. Substitution T/D and clearing powers of D preserve coefficient nonnegativity. This proves the numerator sign on both sides, with r=1 the only positive equality.

## How a proposal is found

At t=1 the exact value and first derivative are matched in p. At high fitness we also match t=0 through first order. This cancels the known endpoint zeros. The program checks the indicated divisibilities of S h−M p by exact cumulative sums. For the quotient it seeks a solution of M(t)z = (S h−M p)/ρ plus a small positive bias. Around the midpoint it solves successive Taylor equations using block elimination by mutant count and rounds to the indicated integer grid. Floating point is used only for finding the proposal. Its accuracy, the Taylor remainder, and even the correctness of the proposal algorithm are immaterial to the sign proof. The separate routine verify_raw reconstructs the full Y and checks the original inequalities using unbounded Python integers in NumPy object arrays. A deficient proposal cannot pass.

Run python3 -I run.py. No files or network are required. The last line gives the existence interval. The following structural calculation explains the choice of graph and is separate from the fitness comparison.

## Classification of neutral tangencies in this family

Take the path of four cliques of sizes \(a,b,b,a\), with all edges between
consecutive cliques and positive integers \(a,b\). Exactly two choices have
\(\Phi'_G(1)=\Phi'_0(1)\), namely \((6,10)\) and \((21,15)\).
This classification concerns the necessary tangency test.

Write \(N=2(a+b)\), \(d=a+b-1\), \(D=a+2b-1\), and \(K=aD+bd\).
For vertex \(i\) let \(u_i\) denote its reciprocal degree,
\(t_i=\sum_{j\sim i}u_j\) and \(V=\sum_i u_i=2K/(dD)\).
With mutant indicators \(x_i\), write \(x^{j\gets i}\) for the configuration
after copying \(i\) into \(j\). Multiplying the fixation equations by total
fitness gives the generator \(L+(r-1)U\), where
\[
 Lf(x)=\sum_i\sum_{j\sim i}u_i[f(x^{j\gets i})-f(x)]
\]
and \(U\) inserts the factor \(x_i\) inside the sum. At neutrality the
fixation function is \(f_0(x)=\sum_i u_i x_i/V\), by direct substitution.
The derivative \(f_1\) solves \(-Lf_1=Uf_0\) with zero absorbing values.
The transient system is invertible by absorption, so differentiating is valid.

Put \(\Delta_{ij}=(x_i-x_j)^2\). Then
\(Uf_0=\sum_{\{i,j\}\in E}u_i u_j\Delta_{ij}/V\).
Set \(f_1=\sum_{i<j}u_i u_j w_{ij}\Delta_{ij}/V\), with symmetric \(w\).
Copying into one endpoint of a disagreement replaces that endpoint in
\(\Delta\), with \(\Delta_{ii}=0\). Collecting coefficients gives the
following sufficient equations for distinct \(i,j\).
\[
 (t_i+t_j)w_{ij}
 -\sum_{k\sim i,\ k\ne j}u_k w_{kj}
 -\sum_{k\sim j,\ k\ne i}u_k w_{ki}
 ={\bf1}_{i\sim j}.
\]
Let \(X,Y,Z,W\) be the values for pairs in the same outer clique, in the
same inner clique, in adjacent outer and inner cliques, and across the two
inner cliques, respectively. For the two remaining types, opposite outer
cliques and nonadjacent outer and inner cliques, the first equation for
these types makes their values equal, and the second gives their common
value \((Z+W)/2\). Substitution and multiplication by \(dD\), with an
additional factor of two in row three, give
\(H(X,Y,Z,W)^T=dD\,z\), where \(z=(1,1,2,1)^T\) and
\[
 H=\begin{pmatrix}
 2(D+bd)&0&-2bd&0\\
 0&2(aD+(b+1)d)&-2aD&-2bd\\
 -2(a-1)D&-2(b-1)d&2aD+3bd&-bd\\
 0&-2(b-1)d&-aD&aD+2bd
 \end{pmatrix}.
\]
A nonexistent same-clique pair when \(a=1\) or \(b=1\) has coefficient
zero in the other rows and in the average, so its auxiliary equation is
harmless. Positive diagonal entries and strict row diagonal dominance
give \(\det H>0\) by continuously scaling the off-diagonal entries from zero.

A uniform single mutant makes each \(\Delta_{ij}\) have mean \(2/N\).
Counting pairs therefore gives
\[
 \Phi'_G(1)=\frac{\ell H^{-1}z}{2NK},\qquad
 \ell=(2a(a-1)D^2,\ 2b(b-1)d^2,\ 6abdD+a^2D^2,\
        2b^2d^2+2abdD+a^2D^2).
\]
Since \(\Phi'_0(1)=(N-1)/(2N)\), tangency is equivalent to vanishing
of the following bordered determinant. Put \(c=a-1\),
\(J=ac+5ab+3b(b-1)>0\). The factorization is
\[
 \det\begin{pmatrix}H&z\\ \ell&(N-1)K\end{pmatrix}
 =-16abKJ\left((c+2b)[c(c+3b)+c+2b]-cb^3\right).
\]
The function check_tangencies verifies this polynomial identity by integer
Leibniz expansion on \(\{1,\ldots,12\}^2\). Both sides have total degree
at most eleven. Terms using the bottom-right entry have degree at most
\(4\cdot2+3\), and others at most \(3\cdot2+4\). Interpolation in each
variable proves the identity everywhere.

The last factor cannot vanish at \(c=0\). For \(c>0\), set \(t=c/b\)
and \(u=b/(t+2)\). Its vanishing is equivalent to
\(u^2-(t+3)u-1/t=0\). The discriminant is \((t+1)^2(1+4/t)\), so
\(\sqrt{1+4/t}=1+2/v\) for some positive rational \(v\).
The positive root gives \(t=v^2/(v+1)\), \(u=(v+1)^2/v\), hence
\[
 a=(v+1)(v^2+v+1),\qquad b=(v^2+2v+2)(v+1)/v.
\]
The first identity makes \(v\) a rational root of a monic integer
polynomial, hence an integer. The second forces \(v\mid2\).
Both \(v=1,2\) work by substitution, giving the stated two cases.

## Minimum among graphs with at most four twin classes

In this section the graphs are connected, simple and unweighted. Each class is a clique or independent set, with all or no edges between each two classes. This covers every graph of neighborhood diversity at most four. Up to isomorphism the example above is the only reducer in this family on at most 32 vertices.

For orders at least four any partition into fewer classes can be refined by splitting classes. Regular graphs have the well-mixed fixation function since the upward and downward rate ratio across every cut is r. The only smaller irregular connected graph is the three-vertex path. In the preceding equations every w equals 2/3 there, so the derivative is 16/45, different from 1/3.

Let n_i denote the class sizes, E their symmetric 0–1 adjacency matrix with diagonal bits for clique classes, d_i the degree in class i, u_i = 1/d_i, T_i = Σ_j E_ij (n_j−[i=j]) u_j and V = Σ_i n_i u_i. On unordered class pairs, including equal classes with at least two members, define

    (Dy)_ij = (T_i+T_j)y_ij
            − Σ_k (n_k−[i=k]−[j=k]) u_k ( E_ik y_kj + E_jk y_ik ).

Write c_ij = m_ij E_ij u_i u_j where m_ij counts unordered pairs of distinct vertices from these classes. The pair generator is killed when the two positions meet, which can happen along any shortest path, so D is invertible. The matrix D is self-adjoint in the inner product with weights m_ij u_i u_j, by counting all allowed one-endpoint changes in both directions. Each move between actual pairs {i,j} and {k,j} has the same weighted rate u_i u_j u_k in either direction. Therefore one can shift D⁻¹ from the edge indicator in the preceding pair equations to the constant vector in the singleton average. This gives Φ′_G(1) = 2 cᵀ D⁻¹ 1/(N V). Thus tangency requires the bordered matrix with blocks [D,1] and [4cᵀ,(N−1)V] to have zero determinant. A nonexistent same-class pair has zero coefficient in all other rows, so the program uses an identity row with zero appended entry.

Sort the four sizes and enumerate every connected labeled quotient and every choice of four diagonal bits. Connectivity is equivalent to positivity of every entry of (I+E_off)^3. This covers the graphs, allowing duplicates. All degrees are below 32, so a zero rational determinant would remain zero modulo both primes 1000003 and 1000033. For each matrix repeatedly replace a block matrix with rows [a,b] and [c,F] by aF−cb, taking a scalar first entry. For dimension t≥2 the new determinant equals a^(t−2) times the old one by the polynomial Schur complement identity. A nonzero final scalar therefore excludes a zero determinant, even when a pivot happens to vanish. Before reduction the matrix entries have absolute value below 4·32²·1000033², and each condensation operates on residues with products below 1000033². Signed 64-bit arithmetic suffices.

Through order 32 there are 1,311,456 descriptions. Only two irregular descriptions survive both primes and they are the two labelings of the stated four-clique path with sorted sizes. This result is restricted to the indicated class of graphs.
