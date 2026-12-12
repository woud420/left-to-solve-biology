# A reflection bound for square-lattice animals

For finite nonempty edge-connected site sets in the square lattice, counted up to translation, I obtain **λ < 4.169**. The enclosure uses the lower endpoint 4.00253 from [Barequet, Rote and Shalah](https://geometry.stanford.edu/lgl_2024/papers/brs-lg4-15/brs-lg4-15.pdf).

[Candidate #3383](https://github.com/woud420/left-to-solve-biology/tree/091afc08dc11e1b3b730cc8d34c42e7521d63cd4/evidence/klarner-constant-lattice-animals/woud420-9) proved 4.177 using fourteen-row strips. This certificate extends the method to sixteen rows. The key change is to **price the two directions of a horizontal gap asymmetrically**, then combine the resulting strip sum and its reflection by the arithmetic-geometric mean inequality. This reduces the required seam history at a vacant site from seven states to three. A pair of short filters on the prefixes recovers the missing information at a distinguished run. The first layer now has 13,151,556 states, including histories, where the earlier representation at this width would require more than 34 million.

The strip decomposition, the local restrictions and the convergence estimate in sections 1–3 and 7 are adapted from #3383. Sections 4–6 give the new proof and checker. The program is self-contained. Run `python3 -I run.py` with Python 3.12 and NumPy 2.2.6. All inequalities used in the proof are checked with integer and rational arithmetic.

## 1. Weights and the strip decomposition

Let W = 16 and D = W−1 = 15. Use all horizontal strips with rows kD through kD+D, k an integer. Call their shared boundary rows seams. A site on a seam has weight b. A site on interior row i of a strip has weight z[i], counting from the bottom starting at 0. The interior weights are symmetric under reflection in the strip midline. The entries z[0] and z[D] in the program are both 1, since seam costs are handled separately. Write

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

For each run generating a child, designate the end facing an earlier run in the processing order as the **first end**. On a seam processed from left to right this is the left end, also by convention for the first run. On a seam with a distinguished run this is the end toward that run. Thus whenever a first end has code 1 or 2, the corresponding neighbor has already been processed. Call the other end the second end. We can reflect a child strip horizontally and vertically to put its distinguished run on the bottom with its first end on the left. Both reflections preserve the site weights. The products used below are unchanged by reversing the order on a seam without a distinguished run.

At a given end let c be the code in the parent and d the code at that same physical end in the child. The following are the exclusions at that end.

1. Both c and d are in {1,2}. The nearest sites of the two indicated runs would coincide or be adjacent in the same row. A new run cannot coincide with a visited one or be immediately adjacent to it.
2. The parent has mask m = c−2 > 0 and d is in {1,2} with bit d set in m. The new seam site at distance d+1 would be adjacent to an occupied interior site of the parent component. As a still unvisited site at the parent step it would then have been taken by that component.
3. At the first end, c is in {1,2} and the child has mask m = d−2 > 0 with bit c set. The child's interior site at distance c+1 touches the earlier run of the parent. Every occupied neighbor of that run inside this strip has already been visited. This follows from the earlier recursive call, or from the preceding component if that earlier run was the parent's distinguished run.

Here bit 1 has value 1 and bit 2 has value 2. The predicate `allows(c,d)` incorporates all three exclusions for the first end. At the second end use the same predicate with a recoded parent code. Replace a 1 or 2 by 5, whose mask excludes both short gaps and nothing else. All other codes stay unchanged. Only necessary conditions are used. We may freely overcount extensions that fail other global restrictions.

## 3. The inequalities for the extensions

Use positive numbers

    A(1) = a,       A(l) = a g e^(l−2) for l ≥ 2,
    X(l,c,r) = A(l) pr[c] un[r].

The arrays pr and un specify the factors for the first and second ends. In particular

    pr = (1, p1, p2, b1, b2, bb),
    un = (1, u1, u2, b1, b2, bb).

For a strip component K assign its interior site weights and a factor X for each of its seam runs except the distinguished one, using the codes measured in K. Let H(l,c,r) be the sum of these products over connected K with a distinguished bottom run of length l, its left endpoint fixed at horizontal coordinate 0. Require its two local codes u,v to satisfy

    allows(c,u) and allows(j,v),    where j = 5 for r in {1,2} and j = r otherwise.

The program checks un[1] = un[2] = un[5], so the right-hand price also uses un[j]. It verifies

    b^l H(l,c,r) ≤ X(l,c,r)                       (1)

for all l ≥ 1 and all c,r. It also proves finiteness of the unmarked strip sum, with horizontal translation factored out and X used for every seam run.

To see sufficiency, induct on the allowed depth of a tree of calls. For any fixed incoming run with parent codes c,r the total weight of trees rooted there is at most X(l,c,r). Indeed, relaxing all child choices to independent ones and using the bounds at smaller depth gives the left side of (1), including payment for the distinguished run. The same bound holds at depth zero where no further children are allowed. Monotonicity then covers all finite trees. The root sum is bounded by the finite unmarked sum. The injective encoding and choice of placement give

    ∑_{n≥1} A_n J^(n/D) < ∞,

where A_n counts translation classes of n-site animals. Consequently λ ≤ J^(−1/D). The program checks J · (4.169)^D > 1 exactly.

## 4. Reflection and the one-sided price

Each ordinary run contributes A(l) for its length. At a short gap of i = 1 or 2 vacancies, the two facing end factors multiply to p_i u_i, because precisely one faces an earlier run. For a short gap with the distinguished run on either side the only factor is p_i, for the ordinary run that faces it. Thus these short-gap factors are invariant under horizontal reflection, as are the interior site weights and the length factors.

For every other end the factors pr and un agree. These are the ends of codes 0,3,4,5, called wide ends here, including outer ends with no next run. Let L and R be the products of the factors over wide **left** and **right** ends respectively, omitting all ends of the distinguished run. The ordinary strip weight, apart from the reflection-invariant part, has factor LR. Define a modified weight using R² instead. Its value on the reflected component uses L². By 2LR ≤ L² + R², the original weight of any component is bounded by the mean of the two modified weights. This applies both with and without a distinguished run.

For a marked component let H*(l,i,j) be the sum with the modified weight and with tests `allows(i,u)` and `allows(j,v)` at the left and right ends of the distinguished run. Reflection exchanges u and v and is a bijection on marked components up to horizontal translation. Consequently

    H(l,c,r) ≤ (H*(l,c,j) + H*(l,j,c))/2,

with j as in section 3. For the unmarked sum, reflection permutes the entire class and it suffices to bound the modified sum. The program therefore needs only transfers for the modified weight. It uses this averaging separately at each application of (1), with a fixed choice of the parent codes.

### Scanning a strip

Scan columns from left to right, bottom to top in each column. Layer 0 handles the bottom two cells as a pair. Layers 1 through W−4 each handle one interior cell. Layer W−3 handles the top two as a pair. The next layer is 0. On a pair, option s+2p specifies the seam and adjacent interior bits respectively.

The frontier holds the last processed cell in each row, initially empty. A positive label identifies its connected component in the processed region. At a new occupied cell join its occupied left and lower neighbors, starting a component if neither is present. At a vacancy erase the old entry in the row. If a component disappears from the frontier it can never meet a future site, so this must finish the entire animal. Allow termination only if no other component remains and there is no further occupation in the current pair. Reject a completely blank first column.

Each finite connected set in the strip has one path to termination up to horizontal translation. Start at its first occupied column and continue with vacant cells after its last occupied site until the frontier empties. Conversely, each terminating path from the start gives one such set.

### Packed labels and closure

Use four bits per row in an unsigned 64-bit word, row 0 low. Zero is empty. A component with lowest frontier row k has label max(1,k). This is unambiguous since rows 0 and 1 are always aligned at the stored layers and must be connected if both occupied.

* In `advance`, when the new cell is occupied, merge two positive labels by replacing the larger by the smaller throughout. A new component gets the current row number. At a vacancy `delete` updates the label if its lowest representative disappears, or applies the termination rule.
* In the bottom pair, any occupied old cells in the pair form part of one block labeled 1, and any new ones will share label 1. The old block is retained with that label precisely when a new site overlaps an old site horizontally in the same row. If there is no such contact, erase the old pair first, relabeling any surviving members above it. Losing the whole old component is incompatible with any new occupation. This simultaneous update is `change` at layer 0. The top pair is processed sequentially.
* The helper `same` produces a 1 in the low bit of each matching four-bit field. It uses bitwise XOR and a four-bit OR reduction. To change all matching labels, multiply that mask by the XOR of the two labels, then XOR into the word. The function `first` isolates the lowest set bit by unsigned arithmetic modulo 2^64. The residue modulo 67 identifies that power of 16. The program checks the lookup table.
* Rejection and termination are represented by the two largest unsigned words. Neither is a frontier since the first field would exceed 1.

The function `initial` proposes a set of layer-0 words by enumerating occupied row intervals and assigning groups with a stack. It includes the all-zero start at index 0. No completeness theorem for that enumeration is needed. The program forms all legal next images in `shift`, stores their exact sorted indices and verifies each lookup. Each layer is in increasing order, so the empty geometry, if present, is first. This is used to reject an entirely blank initial column. In the last layer it checks that all nonterminal images return to the proposed set. Thus no legal path from the start is lost.

### Histories and prices

On either seam each ordinary run receives a at its first site, g at the second and e at every later one. At the next start after i = 1 or 2 vacancies, also charge p_i u_i. At a wide gap only the **right end of the preceding run** receives a factor. It is the square of the indicated wide-end price.

For an occupied seam cell the flag says whether the current run has length one or at least two. At a vacancy the three flags are a long gap (including the initial state), exactly one vacancy after a run, or exactly two. When a third vacancy occurs, determine the mask for the right end by reading the interior bit in the previous column, which is still on the frontier, and the new interior bit. These give distances two and three from the endpoint. Charge the squared right-end price now. If the scan finishes before that step, its factor is 1. Indeed, any occupied interior cell two columns after the run stays on the frontier until this pair is processed in the third column. A left wide end never needs the bits from earlier columns under the modified weight.

The top history varies fastest inside the Cartesian product of bottom and top histories. Each block has size 4, 6 or 9. The program also includes unreachable histories, but starts only with the two initial flags. The function `buildtable` assigns the price index, including the interior weight z[1] = z[W−2] when appropriate. For every geometric transition `Kernel` stores the difference of block starts. In `parts` a history-dependent offset adjusts the old rank within its block to the new one. On interior layers that rank is unchanged. Nine terminal slots and nine rejection slots after the true states accommodate every possible new rank.

### Prefixes and suffixes

Let P bound sums of nonterminated prefixes at layer 0, counting the empty prefix at the initial state. Let Q bound sums of terminating suffixes starting at layer 1, just after the bottom pair. For P apply a full forward cycle from layer 0 dropping terminal and rejected edges, then add one at the initial state. For Q apply the backward recurrence over a full cycle starting and ending at layer 1, assigning one at terminal edges and zero at rejected ones. In each case `solution` checks that the proposed vector is at least its image. Iteration of these nonnegative affine maps from zero counts finite prefixes or suffixes in the limit. This proves the upper bounds. In particular the first bottom pair followed by Q bounds the ordinary unmarked sum.

## 5. Filters for the marked run

Counting horizontal translation classes with a distinguished run is equivalent to fixing its left endpoint at 0. During that run keep ordinary connectivity and the adjacent interior price but omit the ordinary run price. On every occupied bottom step of the run write the length-one flag. The flag only needs to indicate activity when the run closes.

### Prefix filters

For each i let S[i] bound the sums at layer 1 just after the first bottom pair of the distinguished run, requiring `allows(i,u)` for its left code u. The vectors use the states with bottom flag 3, the active length-one flag.

The function `mark_prefix` starts with bounds at layer 0, requires a vacant bottom flag and forces a new occupied seam cell. It accumulates by the preceding gap, retaining the price p_k for the previous neighbor after a short gap of k vacancies. No additional charge applies at a wide gap. Any required squared price for the earlier right end was already charged at the third vacancy.

First use P as input, collecting three vectors for a wide gap, gap one and gap two. For i = 0 take the sum of all three. For i = 3 or 4 omit gap one or two respectively. For i = 5 use only the wide vector.

For i = 1 or 2 require a wide gap **and** a vacant interior bit at distance i+1 to the left. Recover it without storing that history throughout the strip. Starting from P, process i+1 full columns, requiring the bottom seam site vacant in each, and the adjacent interior site vacant in the first of them. After each column add the empty prefix to cover starts with fewer preceding columns. A completely blank initial column is rejected by the ordinary rules, so shorter prefixes do not require any fictitious occupation. At the end use `mark_prefix` for the wide gap alone. The two computations share their first two columns in `heads`.

### Suffix filters

For each j let q[j,1] bound the sums from layer 1 just after the last bottom pair of a distinguished run, requiring `allows(j,v)` for its right code v. The next seam cell is vacant. Inspect up to two more.

* If the next run starts after k = 1 or 2 vacancies, test code k, charge a p_k for the ordinary run and its facing end, then use Q after its first pair.
* At a third vacancy determine the wide code from the two interior bits. Test the code but omit the squared right-end charge, since this is the marked run. Use Q after the pair. Earlier termination has code 0, always allowed.

The function `tail` works backwards through these alternatives, at two intervening vacancies, then one, then at the marked run. Between bottom pairs it uses the ordinary backward recurrence through all other rows.

### Arbitrary lengths

From layer 1 through the remaining rows of a column and the next bottom pair, force the next seam site occupied with flag 3, still paying the interior weight. Multiply this backward transfer by b/e and call it T. During the other layers the marked flag persists and termination is impossible. The function `restrict` reindexes on just this slice, keeping the first bottom flag and all top flags. Every retained transition is checked to land in a block with active bottom or be rejected. On this slice the bottom forced step sends the top flag through unchanged. The function `advance_q` computes the scaled backward transfer.

Take upper bounds q[j,l+1] ≥ T q[j,l] successively. Inserting l−1 further marked occupancies gives

    (b/e)^(l−1) H*(l,i,j) ≤ S[i] q[j,l],

where juxtaposition on the right denotes a dot product. By reflection, to prove (1) it suffices to verify

    b (S[i] q[j,l] + S[j] q[i,l]) / 2
       ≤ pr[i] un[j] · (a if l=1, otherwise a g/e)

for each i from 0 to 5 and j in {0,3,4,5}. Once l ≥ 2 and q[j,l+1] ≤ q[j,l] componentwise, positivity of T makes q[j,l] a bound for **all** subsequent normalized completions for this j. Use that last vector repeatedly as needed while testing longer lengths for other indices. Once all six tails are bounded the right side is constant, finishing the proof for every length.

## 6. Exact arithmetic

The program uses rational parameters and stores nonnegative upper bounds in units of 1/U with U = 2^43. The function `envelope` makes floating-point proposals with an extrapolation from the last increments. Its accuracy is immaterial. The proof uses the subsequent integer inequality checks. Two collections of integer vectors are compressed for storage via binary32 proposals. The function `rounded` requires that conversion back to signed 64-bit integers yields entries at least as large as the original integers. Only these integer read-backs enter the inequalities.

For B = 25, round each multiplier upward to w/2^B. To apply it to an integer v, write v = 2^B h + t with 0 ≤ t < 2^B. The function `cm` returns

    h w + floor((t w + 2^B−1)/2^B).

All multipliers lie in [0,2] and input entries are checked below 2^58. Thus h w < 2^59 and the numerator inside the floor is below 2^52. The result is at most 2v. A backward sum has at most four options per site or pair and therefore fits in signed 64 bits.

Before forward accumulation, `cert` bounds the sum of a whole vector of size n by

    2^24 · (n + ∑ floor(v/2^24)).

The sum of these shifted values is taken in chunks of at most 500,000 entries, each shifted value below 2^34. The program checks that eight times this bound is below 2^63. This covers all contributions including rejected ones, since there are at most four options of cost at most two. The same argument covers sums of groups of marked prefixes. The extra empty prefix is added with a separate size check.

Dot products use three base-2^20 digits of each operand, with values checked below 2^59. In a chunk of at most 250,000 terms each unshifted digit dot product is below 2^58. Shifts, sums between chunks and rational comparisons use unbounded Python integers. Each true layer size is checked below 2^26. Its signed 32-bit offsets and index adjustments therefore fit, including the eighteen terminal and rejection slots. History ranks are below nine and their lookup codes are below 128.

### Recorded checks

The local replay used 40,724,252 geometric states and 227,270,301 states with histories. The prefix and suffix checks had minimum slacks 9,768 and 1,879 integer units. There were 4,533,582 states just after a marked bottom pair. For indices 0 through 5 the tail check succeeded at lengths 11,13,13,11,11,12 respectively. The largest ratio of a checked sum to its required price was below 0.993. The program prints the exact ratio. The interval is printed only after all inequalities pass.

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
