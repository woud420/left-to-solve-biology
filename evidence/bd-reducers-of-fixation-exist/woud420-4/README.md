# No unweighted Bd reducer on at most ten vertices

For every connected simple unweighted graph with 2 ≤ n ≤ 10 the checker certifies a **specific rational fitness** r > 0, r ≠ 1 at which the uniform-singleton fixation probability is at least the well-mixed one. The interval [10,10] records the endpoint N₀ of this exhaustive certificate, the partial target in the brief. The question at larger unweighted orders remains open. The one-vertex case, if included, is already fixed.

The witnesses have only four possible values. Write R = 2^20000. A regular graph gets 2, a graph passing the high-fitness test gets R, and the remaining graphs get 1−1/R or 1+1/R according to the sign of their derivative difference. All irregular comparisons are strict.

| n | Connected | Regular | High | Below 1 | Above 1 |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 2 | 1 | 1 | 0 | 0 | 0 |
| 3 | 2 | 1 | 1 | 0 | 0 |
| 4 | 6 | 2 | 4 | 0 | 0 |
| 5 | 21 | 2 | 19 | 0 | 0 |
| 6 | 112 | 5 | 104 | 1 | 2 |
| 7 | 853 | 4 | 842 | 3 | 4 |
| 8 | 11,117 | 17 | 10,966 | 79 | 55 |
| 9 | 261,080 | 22 | 258,051 | 1,680 | 1,327 |
| 10 | 11,716,571 | 167 | 11,575,243 | 83,666 | 57,495 |

The count at ten and the last three columns are reproducible outputs. Each graph is assigned to its column explicitly as the sorted adjacency codes are traversed.

## Why three signs suffice for finite rational witnesses

Use rates with the state-dependent total-fitness denominator removed. Along each directed edge from i to j the rate is r u_i for a mutant parent and u_i otherwise, where L = 2520 and u_i = L/d_i for degree d_i. These integers clear all degree denominators. Ignore unchanged states. Every nonabsorbing state can reach fixation and extinction. For r > 0 the transient matrix M with positive exit rates on the diagonal and negative jump rates off the diagonal has positive determinant T. Indeed M = diag(exit rates) (I−P) for a transient substochastic matrix P. Its real eigenvalues lie strictly below 1 and its nonreal ones occur in conjugate pairs, so det(I−P) is positive.

Put k = 2^n−2 and let S be the sum of the n Cramer determinants for fixation at the singleton states. The right-hand side is the vector of rates to fixation. The sign of Φ_G − Φ₀ equals the sign of the integer polynomial

    Z(r) = S(r) (1 + r + … + r^(n−1)) − n r^(n−1) T(r).

Its degree is at most k+n−1. In M and in every column replacement, the sum across a row of absolute coefficient sums is at most 2nL. The diagonal accounts for at most nL, and all off-diagonal rates plus the rate to fixation fit in the same budget. Expanding by permutations bounds each determinant's absolute coefficient sum by (2nL)^k. Thus for Z, and also for Z(1±x) by binomial expansion, this sum is at most

    2^(k+n−1) (n²+n) (2nL)^k < 2^20000 = R.

Use k ≤ 1022, n ≤ 10 and 2nL < 2^16. A nonzero first coefficient in increasing degree has magnitude at least one. At x = 1/R all later terms together, after factoring out the first power, have magnitude strictly below one. This works also for the reversed polynomial giving the sign at R. Therefore a positive leading sign at infinity proves the witness R, and a nonzero derivative difference at 1 proves the appropriate one of 1±1/R. The constant difference at 1 vanishes by the neutral formula below.

On a regular graph, across each mutant-resident cut the ratio of the two total change rates is r. The ordinary gambler's ruin recurrence gives the well-mixed formula exactly.

## High fitness

Put T_i = Σ_{j adjacent to i} u_j. For n ≥ 3 a singleton i has extinction probability

    T_i/(L r) + b_i/r² + O(r^−3).

A pair i,j on an edge has extinction probability c_ij/r² + O(r^−3). These expansions follow from the jump chain in 1/r. At zero the transient part only moves up and is nilpotent, hence the inverse system is analytic. Extinction from h mutants requires at least h downward steps and starts at order at least h.

The two downward rates from the pair are T_i−u_j and T_j−u_i. Its upward rate is r(2L−u_i−u_j). Substituting the singleton leading terms gives

    c_ij = (2 T_i T_j − u_i T_i − u_j T_j) / (L(2L−u_i−u_j)),
    b_i = (u_i/L) Σ_{j adjacent to i} c_ij − T_i²/L².

The first singleton coefficient averages to 1, as Σ T_i = nL. Well-mixed extinction is 1/r + O(r^−n). The r^−2 coefficient in Φ₀−Φ_G multiplied by nL² is therefore

    −Σ_i T_i² + Σ_edges (d_i+d_j)(2 T_i T_j − u_i T_i − u_j T_j)/(2 d_i d_j − d_i − d_j).

Each denominator on an edge is positive in a connected graph of order at least three. The program rounds each edge term up conservatively by using one plus its floor. A negative upper bound gives Φ_G > Φ₀ at R by the polynomial bound. Every other case goes to the derivative test.

## Derivative at neutrality

Write x_i for the binary mutant indicator and U = Σ u_i. The neutral fixation function is f₀(x) = Σ u_i x_i / U. The contributions to its drift from the two directions on each edge cancel. Its singleton mean is 1/n.

Let H_ij be the indicator that x_i and x_j disagree, for unordered distinct pairs. Set H_ii = 0. For the neutral generator A, direct updates in the two positions give −A H = D H, where

    (D y)_ij = (T_i+T_j)y_ij
               − Σ_{h adjacent to i} u_h y_hj − Σ_{h adjacent to j} u_h y_ih.

The corresponding pair process can follow any path until the two positions meet. Hence D is a nonsingular transient rate matrix with nonnegative inverse, by its convergent jump-chain series. Its principal minors are positive by the same argument with additional killing.

Differentiate the fixation equations at 1. The derivative of the generator applied to f₀ is cᵀH/U where c_ij = u_i u_j on edges and zero elsewhere. The derivative of the fixation function therefore equals cᵀD⁻¹H/U by the zero boundary data and uniqueness. Each H_ij has singleton mean 2/n. Subtracting the well-mixed derivative (n−1)/(2n), the desired sign is that of

    4 cᵀ D⁻¹ 1 − (n−1) U.

For fast exact validation choose B = 2^35. A floating-point solve proposes an integer vector w near B D⁻¹ 1. All subsequent tests use integers. For e = max |Dw−B1| < B, nonnegativity of D⁻¹ gives

    (B−e) D⁻¹ 1 ≤ w ≤ (B+e) D⁻¹ 1.

Thus the sign of 4 cᵀw − B(n−1)U is certified if its magnitude exceeds e(n−1)U. If this fails, the program computes the sign by exact Bareiss elimination of the bordered matrix with rows [D,1] and [4cᵀ,(n−1)U]. Its determinant equals minus the desired expression times det D, by taking the Schur complement. The run asserts a nonzero sign for each remaining graph.

## Regenerating every graph

Start at one vertex, retaining disconnected graphs as possible parents. To add a vertex of degree k, the old minimum degree must be at least k−1 and every vertex of degree k−1 must be a neighbor. These are precisely the requirements for the new vertex to have minimum degree. Among vertices of minimum degree prefer a minimum neighbor-degree histogram in the integer order of the code. Deleting such a vertex in any graph gives one of the generated parents up to relabeling. Its neighborhood occurs in the extension loop, and the vertex passes the histogram test.

The program orders vertices using color refinement, splitting a tied class by individualizing each possible vertex if needed. Twins can be interchanged. Each output is the actual lower triangle after a permutation. Only equal adjacency codes are merged. Coverage thus holds even without assuming a histogram or a refinement partition distinguishes isomorphism types.

To check uniqueness and the census independently, the program computes the exact number of isomorphism classes by Burnside's lemma. A permutation with cycle lengths k_i has Σ floor(k_i/2) + Σ_{i<j} gcd(k_i,k_j) orbits on unordered pairs. Within a cycle use cyclic distance, and between two cycles use simultaneous rotation. A fixed graph is any union of these orbits. Average over cycle types, with multiplicities n!/Π_k(k^m_k m_k!) for m_k cycles of length k. The number of retained codes equals this total at every order. The connected count is checked again by subtracting multisets of two or more smaller connected components. Connectivity itself is tested by n−1 rounds of reachability from vertex zero.

## Arithmetic and provenance

All graph masks use at most ten bits. Packed adjacency needs 45 bits. Color ranks are at most nine, and each histogram uses at most 9·11^9 < 2^36 before adding the previous rank in higher bits. Doubling to individualize a vertex fits unsigned 64 bits. In the high-fitness sum, T_i ≤ 9L and the sum of absolute intermediate terms is below 10^13. In the derivative check, each row of D has absolute sum at most 36L. The program bounds w by 2^32, so residual computations fit signed 64 bits. It caps e at B and rejects the fast sign when the cap is reached. The scalar product is at most 4·45·L²·2^32 < 2^63, and B(n−1)U < 2^58. Bareiss and counting use unbounded Python integers. No floating-point comparison establishes a mathematical sign.

Run python3 -I run.py with NumPy. This builds on the neutral-pair screen in desk note #1279 by whiteshade15, and the high-fitness expansion in [weighted candidate #2226](https://github.com/woud420/left-to-solve-biology/tree/3066eda388470c5b39906327340b659592153b2c/evidence/bd-reducers-of-fixation-exist/woud420-3). [PR 17](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/17) gives weighted existence. The exhaustive unweighted result here is a separate target.
