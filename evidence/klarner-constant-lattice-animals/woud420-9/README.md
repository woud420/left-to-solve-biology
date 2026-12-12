# An overlapping-strip bound for square-lattice animals

For finite nonempty edge-connected site sets in the square lattice, counted up to translation, I obtain **λ < 4.177**. The enclosure uses the lower endpoint 4.00253 from [Barequet, Rote and Shalah](https://geometry.stanford.edu/lgl_2024/papers/brs-lg4-15/brs-lg4-15.pdf).

[Candidate #3289](https://github.com/woud420/left-to-solve-biology/tree/8c046b2e33bd4a8731881c2997b5f7f96d29ec1c/evidence/klarner-constant-lattice-animals/woud420-8) gave a bound of 4.2 by convolution with local obstacles. This certificate uses a separate construction. Strips overlap on a row, so the interfaces are horizontal runs of arbitrary length. A finite transfer calculation controls the extensions attached to every run. It uses the position of a nearby run and the occupancy of two sites in the next row to rule out incompatible extensions. A componentwise inequality takes care of all long runs.

Run `python3 -I run.py` with Python 3.12 and NumPy 2.2.6. The file is self-contained. Floating-point iteration proposes two vectors. All inequalities used in the proof are tested again using integers and rational numbers.

## 1. Weights and the strip decomposition

Let W = 14 and D = W−1 = 13. Use all horizontal strips with rows kD through kD+D, k an integer. Call their shared boundary rows seams. A site on a seam has weight b. A site on interior row i of a strip has weight z[i], counting from the bottom starting at 0. The interior weights are symmetric under reflection in the strip midline. The entries z[0] and z[D] in the program are both 1, since seam costs are handled separately. Write

    J = b · ∏_{i=1}^{D−1} z[i].

Choose the vertical translation of an animal so that its bottom lies in rows 0 through D−1. Of the D possible placements, take one maximizing the product of its site weights. The product over all D placements of an n-site animal is J^n, hence the chosen placement has weight at least J^(n/D). Horizontal translations are immaterial. We shall bound the sum of weights of these chosen animals.

At the root, start from the leftmost site of the lowest occupied row. In the strip with bottom row 0, take its whole connected component K of occupied sites within that strip. Mark all of K visited. A horizontal run on a seam is a maximal nonempty interval of consecutive occupied sites there.

For each seam run R of K, make a recursive call in the strip across that seam. Inside the new strip take the entire component containing R in the graph on **R together with all still unvisited occupied sites of the strip**. This is a new K with distinguished run R. Mark all its new sites visited before processing any of its own runs. Call recursively at every seam run of this K except R. A component consisting of R alone is allowed.

Use depth-first recursion. On a seam without a distinguished run process runs from left to right. On a seam with a distinguished run, regard that run as first, then process the others on each side moving away from it, left side first. Process the bottom seam before the top one.

Several facts ensure that this gives an encoding.

* Every run encountered is a complete run of the original animal. Initially this follows from horizontal connectivity on each seam. Thereafter each original run is either entirely visited or entirely unvisited before a call. The call adds whole runs, and the distinguished one is already complete.
* There are only finitely many calls. A new run other than the distinguished one consists of newly visited sites and generates just one call. Every occupied site is eventually visited. An interior site is explored within its strip, and at every visited seam run the neighbors on both sides have been explored by the end. A path from visited to unvisited sites would contradict this property.
* Record each K up to horizontal translation, retaining its vertical position within its strip and its distinguished run if present. Keep the ordered tree of calls. Matching each distinguished run with its parent run places the child uniquely relative to its parent. Union recovers the animal up to translation.
* Each occupied interior site is paid for once in its K. Pay for every seam run at the call in which it is distinguished. The root pays only its interior sites directly. Thus the product of these payments is the original weight.

## 2. Restrictions on opposite sides of a seam

A run in a component K has two local codes, one for each end. In measuring a distance from an end, start at the endpoint site and go horizontally outward. Use only the sites of this K.

* If the next run in that direction has exactly i intervening vacancies for i = 1 or 2, the code is i. Its nearest site is at distance i+1.
* Otherwise inspect the row just inside K's strip parallel to that seam, at horizontal distances 2 and 3 from the endpoint. Let m be the occupancy bit at distance 2 plus twice the occupancy bit at distance 3. The code is 0 if m = 0, and 2+m otherwise.

For each run generating a child, designate the end facing an earlier run in the processing order as the **first end**. On a seam processed from left to right this is the left end, also by convention for the first run. On a seam with a distinguished run this is the end toward that run. Thus whenever a first end has code 1 or 2, the corresponding neighbor has already been processed. Call the other end the second end. We can reflect a child strip horizontally and vertically to put its distinguished run on the bottom with its first end on the left. Both reflections preserve the weights. The products used below are unchanged by reversing the order on a seam without a distinguished run.

At a given end let c be the code in the parent and d the code at that same physical end in the child. The predicate `allows(c,d,prior)` excludes just these cases, where prior means the first end.

1. Both c and d are in {1,2}. The nearest sites of the two indicated runs would coincide or be adjacent in the same row. A new run cannot coincide with a visited one or be immediately adjacent to it.
2. The parent has mask m = c−2 > 0 and d is in {1,2} with bit d set in m. The new seam site at distance d+1 would be adjacent to an occupied interior site of the parent component. As a still unvisited site at the parent step it would then have been taken by that component.
3. At the first end, c is in {1,2} and the child has mask m = d−2 > 0 with bit c set. The child's interior site at distance c+1 touches the earlier run of the parent. Every occupied neighbor of that run inside this strip has already been visited. This follows from the earlier recursive call, or from the preceding component if that earlier run was the parent's distinguished run.

Here bit 1 has value 1 and bit 2 has value 2. Only necessary conditions are used. We may freely overcount extensions that fail other global restrictions.

## 3. The inequalities for the extensions

Use positive numbers

    A(1) = a,       A(l) = a g e^(l−2) for l ≥ 2,
    X(l,c,r) = A(l) pr[c] un[r].

The arrays pr and un specify the factors for the first and second ends. In particular

    pr = (1, p1, p2, b1, b2, bb),
    un = (1, u1, u2, b1, b2, bb).

For a strip component K assign its interior site weights and a factor X for each of its seam runs except the distinguished one, using the codes measured in K. Let H(l,c,r) be the sum of these products over connected K with a distinguished bottom run of length l, its left endpoint fixed at horizontal coordinate 0. Require its two local codes u,v to satisfy

    allows(c,u,True) and allows(r,v,False).

The program verifies

    b^l H(l,c,r) ≤ X(l,c,r)                       (1)

for all l ≥ 1 and all c,r. It also proves finiteness of the unmarked strip sum, with horizontal translation factored out and X used for every seam run.

To see sufficiency, induct on the allowed depth of a tree of calls. For any fixed incoming run with parent codes c,r the total weight of trees rooted there is at most X(l,c,r). Indeed, relaxing all child choices to independent ones and using the bounds at smaller depth gives the left side of (1), including payment for the distinguished run. The same bound holds at depth zero where no further children are allowed. Monotonicity then covers all finite trees. The root sum is bounded by the finite unmarked sum. The injective encoding and choice of placement give

    ∑_{n≥1} A_n J^(n/D) < ∞,

where A_n counts translation classes of n-site animals. Consequently λ ≤ J^(−1/D). The program checks J · (4.177)^D > 1 exactly.

## 4. Computing the ordinary strip sum

The transfer graph scans columns from left to right, bottom to top in each column. Layer 0 handles the bottom two cells together. Layers 1 through W−4 each handle one interior cell. The last layer W−3 handles the top two cells. The next layer is again 0. On a pair, option s+2p specifies the seam and adjacent interior bits respectively. The cells in a pair are processed in bottom-to-top order.

### Connectivity

The frontier holds the last processed cell in each row, initially empty. Zero denotes a vacant cell. Equal positive labels indicate membership in the same occupied component of the processed part. At a new occupied cell join the left and lower neighbors if present, creating a new component if neither is present. A vacancy erases the previous entry in that row. If a component disappears from the frontier it can never meet a future site. This step must therefore finish the animal with no other component left and no later occupation in the current pair. It is a terminal edge. Reject an entirely empty first column.

The rules in `shape_change` relabel components by order of appearance. The queue in `geometry` constructs all reachable labeled frontiers. A connected set in the strip, translated so its first column is at 0, gives one path to termination, scanning vacant cells after its final occupied cell until the frontier empties. Conversely a terminating path gives such a set. In the graph, −1 denotes termination and −2 rejection. After expansion to histories these become the layer size and the layer size plus one, respectively.

### Prices for runs and gaps

On either seam each ordinary run receives factor a at its start, g at the second site and e at every later site. Between consecutive runs at gap i = 1 or 2 the two facing end factors multiply to p_i u_i, since precisely one of them faces an earlier run. At a gap touching a distinguished run there is only p_i, the factor for the neighboring run. For wider gaps and outer ends the two tables agree at codes 0,3,4,5, so those end factors depend only on the interior bits. These rules explain why choices of order on a reflected strip cause no weight change.

The function `tags` updates a flag at a seam when the pair of cells there is processed.

* Flags 14 and 15 denote an active run of length one and length at least two.
* Flags 8 and 9 denote one seam vacancy after a run, remembering the interior bit. Flags 10 through 13 denote two, remembering both bits with the more recent bit low.
* Flags 0 through 7 mean at least three vacancies or no preceding run. They store three interior bits, newest low, with missing bits zero.

At the next start after one or two vacancies, charge the short-gap product. On the third vacancy the previous right end is known to have a wide gap. Charge its factor from the second and third interior bits. At the next start after at least three vacancies charge the new left end using the bits two and three columns back. If the scan terminates before a trailing gap reaches three, its missing end factor is 1. Indeed, any occupied interior cell two columns after the run would still be on the frontier until the third column was processed at that seam.

The prices indexed by `tags` are the tuple h in the program. Every occupied member of the adjacent interior row also receives z[1], which equals z[W−2]. Other interior sites have their own row weights.

For a nonempty frontier, `Domain` gives each seam the two active flags if the seam is occupied. Otherwise it gives the seven vacancy flags compatible with the last interior bit. The two histories are stored in Cartesian product order, top flag varying fastest. The empty initial frontier has only flags 0,0. Unreachable combinations cause no difficulty. `Kernel` expands the two boundary transfers with the flag updates. `Packed` stores each middle transfer as a destination block plus the unchanged offset in the history product. From an empty frontier the offset is zero, also the correct pair of initial flags when an interior occupation starts a component.

### Prefixes and suffixes

Let P bound the sums of all nonterminated prefixes at layer 0, including the empty prefix at the initial state. Let Q bound the sums of all terminating suffixes starting just after the bottom pair, at layer 1. For P the program applies a full forward cycle from layer 0, dropping terminal edges, and adds one at the initial state. For Q it applies the backward recurrence over a full cycle starting and ending at layer 1, assigning value one to terminal edges and zero to rejected ones. In each case `envelope` checks that the proposed vector is componentwise at least the result. Both transformations are nonnegative affine maps. Iteration from zero counts all finite prefixes or suffixes in the limit, so the vectors are upper bounds. In particular, processing the first bottom pair and using Q proves finiteness of the ordinary root sum.

## 5. A distinguished run of any length

Counting horizontal translation classes with one marked bottom run is equivalent to fixing its left endpoint at 0. Factor a path of this kind just after the first bottom pair of the marked run. During this run use the same connectivity transitions but replace its bottom flag by 14 at every occupied step. No ordinary charge a, g or e is made for the marked run. The adjacent interior site is still paid for each time. Only the distinction between an active and a vacant seam matters when the run closes.

For a left code u, `starts` computes a row vector S[u] on the layer-1 states with flag 14. Take all prefixes bounded by P for which the bottom flag is vacant, force a bottom occupancy and sum into the resulting states. The old flag determines u. For a short gap u = 1 or 2 retain the factor p_u due to the preceding run. For a wide gap the preceding right end was priced already. In either case the marked left end itself is free.

For fixed parent second-end code r, `suffix` bounds the completions after the last marked bottom pair, conditioning the right code v by `allows(r,v,False)`. The next seam site must be vacant. The following two determine v.

* If the next run starts after i = 1 or 2 vacancies, retain the price a p_i for its first cell and the end facing the distinguished run. Use the ordinary suffix Q after this pair.
* On a third vacancy, determine v from the interior bits and omit the marked right-end charge. Again use Q after this pair. A path terminating earlier has v = 0, which is always allowed.

The calculation works backwards, first at two intervening vacancies, then one, then at the last marked pair. Between successive bottom pairs it propagates through all remaining rows by the ordinary backward recurrence. Call the resulting column vector on layer 1 with bottom flag 14 q[1].

One more forced occupancy of the marked run defines a nonnegative backward operator. From layer 1 process the rest of a column normally, then a bottom pair with the seam occupied and flag reset to 14. Include the adjacent interior weight as usual. Multiply this operator by b/e and denote the result by L. The functions `restrict` and `extend` implement L. The bottom flag persists throughout the other layers, where termination is impossible while this bottom cell is occupied.

Successively use upper bounds q[l+1] ≥ L q[l]. Because of the factor b/e, we have

    (b/e)^(l−1) H(l,c,r) ≤ ∑ S[u] q[l],

where the sum takes u allowed by `allows(c,u,True)` and each term is a dot product. For l = 1 the right side is an upper bound from the marked prefix and suffix. For larger l it inserts exactly l−1 further marked occupancies. Thus (1) follows by checking

    b · ∑ S[u] q[l] ≤ pr[c] un[r] · (a if l=1, otherwise a g/e).

Once l ≥ 2 and q[l+1] ≤ q[l] componentwise, the same vector q[l] bounds **every further normalized completion**, by positivity of L. The right side is constant from length two on. The program checks all six first-end codes. It checks that second-end codes 2 and 5 have the same predicate and factor as 1 before omitting the duplicate calculations.

## 6. Exact arithmetic and replay

All parameters b, z, a, g, e, pr and un are rational. The program stores nonnegative vector entries in units of 1/U with U = 2^44. Each multiplier is rounded up to a multiple of 2^(−25). A scaled multiplication of an integer v by a multiplier w/2^25 is rounded upward by `ceilmul`. For B = 25, split v = 2^B h + t with 0 ≤ t < 2^B. The result is

    h w + floor((t w + 2^B−1)/2^B).

The program checks that v < 2^58 before transfer and that every multiplier is at most 2. Thus w ≤ 2^26, the first term is below 2^59 and the numerator inside the floor is below 2^52. The rounded result is at most 2v. A backward sum has at most four options, so fits in signed 64 bits. For forward sums `addto` checks the existing maximum plus the product of the largest contribution and the maximum number going to one destination, in Python integers. It then performs the additions. Adding the empty prefix is safe by the separate size check.

The dot products use three base-2^20 digits per entry and lengths below 2^22. Each unshifted digit dot product is below 2^62. Shifts, sums and the final rational comparisons use unbounded Python integers. The layer sizes are checked below 2^28 before forming signed 32-bit offsets. There are at most 49 histories per block. Rejection and termination use the two positions after the true states.

The floating-point proposal is accelerated by a scalar estimate of the geometric decay of its last increments. Its convergence rate and accuracy are immaterial to the proof. A proposal must pass the integer inequalities before any interval is printed.

The local replay used 4,576,855 frontier partitions and 67,223,654 states including histories. The minimum integer slacks for P and Q were 21 and 2,148 units. For second-end classes 0,1,3,4 respectively the tail test succeeded at lengths 10,11,10,10. The largest ratio to a required run price was below 0.999. The exact ratios are printed by the program.

## 7. A convergence property of the strip construction

The same decomposition gives a sequence of upper bounds converging to λ even if all local restrictions are dropped. The error can be bounded explicitly. This argument is independent of the numerical certificate.

For width W and positive rational t, let C_W(t) be the sum of t to the area over connected sets in the strip containing a fixed bottom site. This is an ordinary strip transfer sum with a marked site. It can be calculated as a finite rational linear system whenever finite. One can restrict to states reachable from the start and leading to an accepting path. On this finite graph convergence of the total path weight is equivalent to convergence of every entry of the matrix geometric series, by attaching fixed positive paths at the two ends. It can be certified by a nonnegative solution to the suffix equations, or by the rational inverse when the series converges.

Take 0 < t < 1 with C_W(t) finite, give the interior sites weight t and take all run prices X(l) = t^l. With no restrictions the sum for a marked run of length l is at most t^(−l) C_W(t), since the run contains its fixed first site. Set

    b = t² / max(1,C_W(t)).

Then b^l t^(−l) C_W(t) ≤ t^l. This proves the required inequalities. The ordinary unmarked strip sum at t is also finite. For example, on a strip of fixed width one may join any connected set to the bottom by filling a vertical segment of at most W sites in its leftmost column. Translating that column to 0 gives an object counted by C_W(t). There are at most 2^W preimages and the new weight is at least t^W times the original. We get

    λ ≤ (b t^(W−2))^(−1/(W−1)).

Let R_W be the infimum of the displayed upper bounds over the indicated rational t. Let B_n count n-site sets in the strip up to horizontal translation, with the vertical positions fixed. Write μ_W = limsup B_n^(1/n). We have μ_W ≤ λ since B_n ≤ W A_n. We will show, for W ≥ 4 and either (m,L) = (1,λ) or (m,L) = (W,μ_W),

    λ ≤ R_W ≤ L · (W+1)/(W−1) · (m L (W+1)²/4)^(1/(W−1)).     (2)

First, A_n ≤ λ^n. Indeed, one may concatenate any k translation classes of size n in consecutive disjoint intervals of columns. Translate each new class vertically to match the lowest occupied sites of the two abutting columns. The result is connected. The boundaries between classes are recovered by splitting after each successive n sites in column order. Every intermediate column is occupied, so the split is unique. This gives A_n^k ≤ A_{kn} and the assertion follows by taking roots.

Second, B_n ≤ W μ_W^n. For fixed n form the symmetric W by W matrix T whose entry (i,j) counts objects contributing to B_n with lowest left-column site in row i and lowest right-column site in row j. Horizontal reflection gives symmetry. Concatenating k classes with matching rows as above shows the sum of entries of T^k is at most B_{kn}. By the Rayleigh quotient at the all-ones vector the largest eigenvalue of T is at least B_n/W. Its kth power is an eigenvalue of T^k, at most the largest row sum and thus at most B_{kn}. Taking roots and then a limsup proves the second estimate.

For either pair (m,L) we now have

    C_W(t) ≤ m ∑_{n≥1} n (tL)^n = m tL/(1−tL)²      when tL < 1.

The factor n bounds the number of placements of a class with a site at the chosen point. Let t approach q/L through rationals, where q=(W−1)/(W+1). The bound tends to m q/(1−q)² ≥ 1. Substituting in the definition of b and the bound on λ gives (2).

Thus both the strip lower bound μ_W and the upper bound R_W approximate λ with relative error O((log W)/W). Even without evaluating the infimum exactly, one can retain the best certified bound so far in an exhaustive enumeration of widths and rational parameters. Rational upper approximations to the roots can be checked by integer powers. The local restrictions in the main certificate give a much sharper bound at moderate width.
