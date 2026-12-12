# First-hit restrictions and interpolation for square-lattice animals

For translation classes of nonempty finite edge-connected subsets of the square lattice I obtain **λ ≤ 21/5 = 4.2**. The lower endpoint 4.00253 of the reported interval comes from [Barequet, Rote and Shalah](https://geometry.stanford.edu/lgl_2024/papers/brs-lg4-15/brs-lg4-15.pdf).

[Candidate #2367, woud420-7](https://github.com/woud420/left-to-solve-biology/tree/abc01a744a4896c2ff8e51b5a71ac35c3fe7a509/evidence/klarner-constant-lattice-animals/woud420-7) presented a bound of 4.225 using restrictions between the pieces at a cut. The new proof classifies one side of a cut by **the first restriction it triggers**. For k tests this needs only k+1 bounds per child, compared with the 2^k masks in #2367. The program can afford up to twelve tests at a cut. A second change lets distinct transitions use different subsets of the same inherited obstacles. The program adds configurations progressively, revisiting the transitions that can benefit from them. Finally, an insertion argument lets even a partially retained obstacle set constrain the estimate through the neighbors of the missing obstacles.

This work builds on [Bui's convolution method](https://arxiv.org/abs/2511.00461) and the [Épi certificate](https://github.com/BakeLab/Epi-results/tree/main/mathematics/klarner) as encoded in [candidate #2118, woud420-6](https://github.com/woud420/left-to-solve-biology/tree/7cafe862b6c07884eb0814bd74c4925bbb800dc0/evidence/klarner-constant-lattice-animals/woud420-6). The source file certificate.json.gz has SHA-256 921fcaac5e43f69b2fceb311146215e5aa01d5492e00045c78fc5354a72675f2. The program reuses the seed encoding and geometric checks from #2367. All 1,186 seed decompositions and 10,539 leaves are checked here. No prior numerical upper bound is needed.

## Objects and their decompositions

Set z = 5/21. For a nonempty core O and forbidden set H disjoint from O, count finite connected sets A containing O and avoiding H, with weight z to the power |A|. Coordinates are fixed. For the proof use a finite square torus of side M, with both coordinates reduced modulo M and the same four-neighbor rule. Choose M sufficiently large that all local configurations, isometries on them, tested neighborhoods and reachability rectangles below embed without wraparound in translated coordinate charts. This is possible since the certificate uses finitely many of them. Every lattice isometry used here induces a torus automorphism. Objects being counted may still wind around the torus.

The root has core {(0,0)} and forbidden set {(−1,−1),(−1,0),(−1,1),(0,−1)}. Translate the lowest site of the leftmost occupied column of any animal to the origin. This gives a unique representative of each translation class and it avoids the four sites. For a fixed area cutoff n, the representatives lie within n steps of the origin, so increasing M if necessary injects them into the torus root class with area preserved.

Write N(O) for the union of the four-neighbor sets of sites in O. Each template has a connected core. Its derivation uses the following operations, checked by the program.

- Split on a site outside O ∪ H. The vacant branch adds it to H, and the occupied branch adds it to O. A temporary core can be disconnected.
- Close a branch if O is connected and N(O) lies in O ∪ H. Only O is possible.
- Peel off part of O, pay for the removed sites in powers of z and add them to H. The smaller core must be nonempty and connected. Every site of N(O) outside O ∪ H must still neighbor it. Thus every occupied component outside O retains an attachment.
- Match a child to a template by a lattice isometry taking its core exactly to the template core. The image of its forbidden set must contain the template forbidden set. Record the surplus for possible use as additional obstacles.
- At a cut pay for a removed part of O and partition the rest into two or three nonempty connected groups. Reserve each site of D = N(O) ∖ (O ∪ H) for a specified adjacent group, checking the incidence even if there are several choices.

Give every occupied D site to its designated group. Among occupied sites outside O ∪ D give each **whole connected component** to one group it touches. Every such component touches an occupied D site by connectivity. A designated group gets priority, and any other ties are resolved in fixed order. Each piece is connected and avoids H, the core sites outside its own group and the D sites reserved for other groups.

Every encoding within a branch is injective. The pieces in their original coordinates together with the paid sites recover A by union. Areas add. Relaxing restrictions on the pieces therefore gives upper bounds.

The program simplifies children before choosing the priority group. A child without any free neighbor is paid for in full. A template with a single derivation leaf leading to one child without newly occupied tests can be followed directly. Such a derivation has no splits since both arms of every split have leaves. Its peels and isometries preserve the property that all original D sites still in the piece neighbor the surviving core. Peeled sites remain forbidden in the full constraints. The priority group is the original group corresponding to the designated surviving child.

## Incompatible sites across a cut

Call an occupied site outside O ∪ D exterior. An exterior site of a later piece cannot equal or neighbor any site of the priority piece. It cannot touch O, by the definition of D. Contact with an occupied D site of the priority piece would have assigned its whole component there. Contact with a priority exterior site would put the two sites in the same component.

Use common parent coordinates for two simplified children with cores and full forbidden sets O₁,H₁ and O₂,H₂. The first is the priority piece. Consider available sites p in the first and q in the second, with q outside N(O₂). Here availability excludes both the core and the full forbidden set including the surplus. By the simplification property, q can only be an exterior site if occupied.

Write C(u) for u together with its four neighbors. The checker accepts a conflict if any of these conditions holds.

1. p and q coincide or are neighbors.
2. Blocking H₁ ∪ (C(q) ∖ O₁) disconnects p from O₁.
3. Blocking H₂ ∪ (C(p) ∖ (O₂ ∪ N(O₂))) disconnects q from O₂.

In fact, if q occurs, the first piece avoids C(q). If p occurs, all sites of the second piece outside its core and its core neighbors must avoid C(p). Both pieces must connect their occupied sites to their own surviving cores. Reachability is tested in the bounding rectangle of the core, target and blocked sites with a margin of one site. Any excursion outside the rectangle, including a path around the torus, has endpoints on its unblocked boundary. It can be replaced by a route along that boundary.

A test specifies a nonempty set in the priority piece and sets in all later pieces, at least one of the latter nonempty. The program proves a conflict for every pair across these two sides. Consequently, if either side uses any of its test sites, the other side must avoid all of its corresponding sites.

## A cover indexed by the first hit

After fixing priority we may choose either side as X, with the other side called Y. One side is a single child and the other is a tuple of one or two children. Use weights at the same positive parameter for each child. Take k ordered tests numbered 0 through k−1. A side hits a test if some member uses a specified site.

Let x(i), for 0 ≤ i ≤ k, bound X objects avoiding every test strictly before i. Let y(i), for i < k, bound Y objects avoiding just test i. Let y(k) bound all Y objects. For a tuple these bounds can be products of the corresponding child bounds, ignoring all remaining restrictions between members of the tuple. We may lower x(i) to the minimum of x(0), …, x(i) and y(i) to the minimum of y(i) and y(k) by containment of classes.

Define nonnegative numbers c(i) successively by

    c(i) = max(0, y(i) − sum of c(j) for j < i).

For a fixed X object, let i be its first hit, or k if there is none. The total weight of its compatible Y objects is at most y(i), hence at most the sum of c(j) for j ≤ i. Now sum over X objects. The objects contributing to c(j) are precisely those avoiding the first j tests. Interchanging the sums gives the upper bound

    sum over j = 0, …, k of c(j) x(j).

The unconditional product x(0)y(k) is also an upper bound. The program uses the smaller one. No subtraction of overlapping classes using only upper estimates is needed. With no tests the ordinary product suffices.

## The finite system

A state adds a set E of forbidden sites to a template. At every derivation leaf the program discards the term if any site in E was tested occupied, including sites later peeled. For a surviving term and a requested child mask, the child may inherit the union of the following three sets.

- The full surplus from the template fit and any simplification steps.
- The image of E under the composed isometry.
- All sites specified absent by that child's mask.

Any subset of this union is valid, even for the additional restrictions in the cover. The program restricts attention to listed sites outside the child core and template forbidden set. Call the union on those sites the request r. For a given transition it can use **any stored state of the same child template whose extra sites are a subset** of these known absences. Different requests to the same template can use different subsets.

## Using requested absences beyond a stored subset

Let F(r,u) denote the total weight at parameter u for a particular template with additional absent sites r. Work for now on the finite torus. If a stored set e is a subset of r, then F(e,u) is an upper bound. A stronger bound can use two projections and the sites next to the missing obstacles.

Put B = r ∖ e. Take S to be any subset of N(B) outside the core, the template walls and r. Then

    (1+u) F(r,u) ≤ F(e,u) + u F(r ∪ S,u).

Indeed, from each object avoiding r that meets S, insert the lexicographically least site of B adjacent to an occupied site, using the fixed local coordinates of the template. The site lies outside the core and the template walls. The result is still connected and avoids e. Its weight has gained a factor u. The construction is injective since intersecting the image with r recovers precisely the inserted site. Deleting it gives the original object. The images are disjoint from the objects avoiding r. Therefore F(e,u) covers both F(r,u) and at least u times the difference F(r,u) − F(r ∪ S,u). If B meets the core neighborhood we can apply the same insertion to every object avoiding r, and the final term on the right can be set to zero.

The program uses S consisting of the listed neighbors eligible for this enlargement. At most 2 insertions are used in a chain, choosing a stored subset for each successive request. At z, each such step combines a stored value a and a bound b for the enlarged request into

    (a + z b)/(1+z).

An insertion from the core uses b = 0. A chain ending in a direct reference can be padded by repeating that reference since combining a with itself returns a.

## Why a finite vector suffices

The program verifies a positive vector v, with each entry **strictly greater** than the sum of the branch bounds calculated from it at z. These bounds can use the interpolation chains above. The following argument accounts for the extra site in an insertion.

Each template i with core Oᵢ is assigned an integer Pᵢ strictly between 0 and 5|Oᵢ|. The program starts with the largest permitted values, decreases them by relaxation, then checks the range and the following inequality for every simplified branch paying s sites with child labels m.

    Pᵢ ≤ 5s + sum over children of (Pₘ − 1).

Fix 0 < t ≤ 1, and suppose the torus weights of all stored states at u = tz are at most their entries in v times t to the power Pᵢ/5, with i the corresponding template. Then a requested child of label m using a bound w computed at z has weight at u at most

    w times t to the power (Pₘ − 1)/5.

For a direct reference this is immediate. For an interpolation step use the preceding inequality for the enlarged request by induction on the chain length. With the common power of t removed, the bound for the new request is at most

    (t^(1/5) a + tz b)/(1+tz) ≤ (a + z b)/(1+z).

Both coefficients on the left are increasing in t on this interval. For the first coefficient the sign of the derivative is the sign of 1 − 4tz, nonnegative because z ≤ 1/4. The second coefficient is increasing by direct differentiation. Rounding an upper bound upward at z remains valid.

Thus all masks of a given child have a common scaling factor. The bounds x and y in the first-hit calculation scale by the product of the factors on their own side. Every c scales as y does. The entire cover and the unconditional product therefore acquire the product of all child factors. In this argument the coefficients c may be calculated from the rounded upper bounds at z. The cover is valid for any such upper bounds, and the scaled coefficients give a valid cover at u. A branch paying s sites contributes one further factor t^s. By the checked exponent inequality its bound at u is at most its bound at z times t to the power Pᵢ/5.

For any sufficiently large torus the state weights are polynomials in u. Their least degrees are the corresponding core sizes. Hence for all sufficiently small positive t they are strictly less than the scaled vector. At a first equality for any state all the assumed bounds would still hold by continuity. Applying its branch estimates just proved, including the strict slack in v, gives a strict inequality again. There can be no such equality through t = 1. This proves the bound by v uniformly in the torus size.

Every fixed area cutoff of the lattice series for translation classes injects into a sufficiently large torus root class. The partial sums at z = 5/21 are thus uniformly bounded. Convergence and the root test give λ ≤ 21/5.

### Strictness at the reported endpoint

In fact **λ < 21/5**. Keep the same system and vector and increase z to Z = (1+δ)z ≤ 1/4. Put R = 1+δ. The same interpolation proof works with Z. Each insertion step adds at most a factor R to a common bound on the increase, since for k ≥ 0

    (a + Z R^k b)/(1+Z) ≤ R^(k+1) (a + z b)/(1+z).

So R² times each checked child bound suffices for every mask, including direct references. By the same scaling of the first-hit cover, the increase factor for a branch with d children is at most R^(2d+s), including its power of the parameter. The program checks d ≤ 3 and s ≤ 63. If Bᵢ is the checked sum in state i, then R^69 Bᵢ < vᵢ still holds simultaneously for all states for sufficiently small δ > 0, by strict slack and finiteness. The torus argument now gives λ ≤ 1/Z < 21/5. The closed interval in the output uses the simpler rational endpoint.

## Data, search and exact arithmetic

Run `python3 -I run.py` with Python 3.12 and NumPy 2.2.6. The geometric data are embedded as Base85 text wrapping zlib-compressed data. The program rebuilds the equations and proposes a vector numerically. The proof depends on the geometry checks, the checked integer exponents and the final integer inequalities.

In SEEDS each line gives the occupied and forbidden sets, then a prefix tree. Letter pairs encode coordinates with M as zero on each axis. An underscore denotes the empty set. A question mark introduces a split, vacant arm first. A minus sign specifies a peel, a period closes a branch and an equals sign introduces a template index. A star gives three slash-separated lists specifying group numbers on sorted occupied sites with zero for the removed block, zero-based owners of sorted free neighbors, and template indices in group order.

A CONTACTS line begins with the template index, leaf index and priority child index after simplification, all zero-based. The next integer is 1 for X equal to the priority piece or 2 for X equal to the later tuple. The remaining words give the ordered tests, each with sets in local child coordinates separated by slashes, priority piece first and then the other children in their original order.

RANKINGS lists sites in priority order within 9 Manhattan steps of each core. Each template starts with a byte giving the list length. Site indices refer to the lexicographically sorted sites in that neighborhood outside O ∪ H. An index below 255 takes one byte. Otherwise a 255 byte precedes a byte holding the index minus 255. The order is a heuristic based on distances and estimated occupancy. All that matters for validity is using the actual coordinates and checking the admissibility of every retained set.

The low eleven bits of a state code give its template index. Higher bits encode the extra obstacles, lower positions preferred. The initial queue from the root retains at most two sites. If the second would fall outside the first 85 positions, it retains just the first. Each term record stores its parent, a token giving the branch number and area shift, and its child references. The proposals use 10 rounds of refinement. A floating-point power iteration estimates how much individual transitions influence the system. For influential requests the program searches for a tighter available subset, adds up to 149,000 configurations per round and revisits the requests. To rank possible additions, the program searches outward from the child core through sites allowed by its current projection. It favors omitted obstacles at short distances, searching at most 10 steps. One final pass revisits references without adding any states. It gives extra attention to requests still using projections with at most two obstacles. The subset lookup uses one bit for each available configuration of the requested template. It removes bits that require an unavailable site. Each new or revised reference is checked against the request. The selected subsets and vector are only proposals until checked.

The checker rounds the proposed entries to integer units of 1/D for D = 558,000,000 and checks they lie in (0,3]. Each power of z is rounded upward by integer division. Scaled products use ceil(ab/D), including products of prices and counts. Interpolation rounds (pa+qb)/(p+q) upward at each step, with p/q = 21/5. The code reserves the first index after the state vector for a zero value, then assigns one index per chain. It checks all the base indices and verifies that (3D+1)(p+q) fits in signed 64-bit arithmetic. The cover costs are computed exactly on the resulting integer bounds. The cumulative price is the largest y seen so far.

A single child is bounded by 3D in scaled units and a later tuple by 9D. Since each price is bounded by its corresponding y, every product before rescaling is at most 27D², also when X and Y are exchanged. The verifier checks this bound plus the rounding allowance against 2⁶³. It allows at most 13 summands per cover. The unconditional product caps each cut at 27D after rescaling. The number of terms bounds every row length and the verifier checks the resulting sum bounds against 2⁶³. All residuals must be strictly positive.

The local replay checked 2,653 cuts with 171,941 pairs, 1,867,234 states, 15,440,725 terms and 3,231,397 interpolation chains. The minimum integer slack was 41 units. Small differences in floating-point choices can change which admissible system is tested. The program prints the interval only after the integer checks succeed.
