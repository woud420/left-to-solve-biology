# Exact maximum tangle crossing number at 24 leaves

**γ(24)=118.** The interval [118,118] is for the unrestricted maximum over both rooted binary trees and their matching. A 118-crossing lower bound was already given by [darbybailey in PR 256](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/256). The new result is a matching universal upper bound. Earlier upper bounds include 124 in [PR 135](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/135), 121 in [PR 307](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/307) and 120 in [PR 308](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/308).

The computation generates only pairs of shapes satisfying two necessary inequalities, using a recurrence on the number of cherries in the subtree and the number of opposite cherries it contains. Of 394,995 candidate pairs, seven survive a stronger projection test. A matching forcing even 119 crossings would have to give a complete four by six grid in every one of these cases. A common averaging argument then excludes all seven.

Run `python3 -I run.py`. The computation uses only integers and the standard library. It prints an attaining witness, the counts below and finally the exact interval.

## Signs and the example

Use the matching edges as labels. At a pair of internal vertices with child sets A,B and E,F put

    M[(A,B),(E,F)] = |A∩E| |B∩F| − |A∩F| |B∩E|.

The terms count agreements and disagreements for pairs whose two lowest common ancestors are those vertices. Every pair occurs once. Inverting either split changes the sign, and all split flips are independent. Thus

    G = max xᵀ M y = max_x Σ_j |(xᵀ M)_j| = 276 − 2 crt(T),

with x,y sign vectors on the two sets of internal vertices. The second equality uses independent optimization of all the right signs. We must exclude G≤38.

The example in `witness` has four left groups of six leaves and six right groups of four leaves. It uses labels 6i+j for the match in group pair (i,j), starting at zero. The checker verifies the common leaf sets and computes M directly. The rows strictly above the six-leaf groups couple only to columns inside four-leaf groups. All other rows couple only to the columns strictly above the four-leaf groups. Thus the two blocks have independent signs. Enumerating the signs on the smaller side of each block and optimizing the other side gives 18 and 22. Hence G=40 and the minimum crossing number is 118.

## Directional expectations

A cherry has two leaf children. Its row in M has just one nonzero entry of magnitude one, for the pair it contains. Fix a left tree T, a right tree U and a matching. Give the left noncherry vertices independent fair signs, optimize the right signs for those rows, then set each left cherry sign to contribute one. The expected score is a lower bound on G. This directional estimate works separately in both directions.

At a split of U color its two child sets red and blue. All other labels are uncolored. If a left subtree has R red and B blue labels and its first child has r red and b blue, its absolute coefficient in this column is |rB−bR|. Deleting uncolored leaves and suppressing unary vertices keeps all nonzero coefficients. The suppressed vertices have coefficient zero. Record as marked the original cherries retained with both leaves. A newly created cherry is unmarked and its sign remains fair.

Let z count the marked cherries with one red and one blue leaf, and let A be the decreasing list of nonzero absolute coefficients outside the marked cherries. This column contributes

    z + F_A(0),    F_A(t)=E |t+Σ_i A_i ε_i|,

with independent fair signs ε_i. A right cherry always contributes one, also when it is a common cherry. Columns need not be independent since their expectations add.

### Comparing coefficient lists

Within a state retaining all data needed for continuation, list A may replace D for minimization if F_A(t)≤F_D(t) for every integer t. Condition on the signs of all coefficients added later to get this shift. The routine `retain` tests lists by increasing total. It suffices to test 0≤t≤sum(A) since both functions are even and afterwards F_A(t)=t≤F_D(t) for t≥0.

The code computes the signed-sum distribution by adding each magnitude with both possible signs. For the resulting symmetric integer variable S, the first forward difference of E|t+S| at zero equals Pr(S=0). From index t to t+1 the difference increases by 2 Pr(S=−t−1). This follows from the two linear pieces of the absolute value and gives the entire curve. To evaluate an unshifted mean one can first condition on the largest magnitude and use it as a shift on the remainder. If it dominates the sum of the others it equals the answer.

Costs are scaled by 2^24. There are at most 23 signs in a list. The sentinel 1000 before scaling exceeds the number 276 of all pairs. Cache limits allow recomputation and do not bound a search.

## The first inequality for one shape

For a subtree U, let D(U,k) be the lower bound in `first` on its sum of expected column scores given k whole marked left cherries below it. Here the remaining labels have no restrictions. A leaf has cost zero at k=0. A cherry has cost one at k=0 or 1.

Consider larger U with children U₁,U₂ of sizes a,b. If i,j marked cherries are whole below the respective children and z cross the split, then

    k=i+j+z,    0≤z≤min(a−2i,b−2j).

Project onto the labels of U and contract the whole marked cherries on the left. The possible projected leaves have the following counts, by their vectors of red and blue multiplicities.

    (1,0)  a−2i−z      (2,0)  i
    (0,1)  b−2j−z      (0,2)  j
    (1,1)  z

The routine `free` allows **any** binary tree on this multiset. It enumerates every division into two nonempty submultisets up to exchange, computes the absolute root determinant from their totals, and merges it with the lists from the two parts. With one item or only one color the list is empty. The list comparison applies because the parent needs only the totals and resulting coefficients. Thus the fee

    c(a,b,i,j,z) = z + min_A F_A(0)

in `fees` is a lower bound for the actual column, and

    D(U,k) = min_{i,j,z} D(U₁,i)+D(U₂,j)+c(a,b,i,j,z).

Choices on different columns may ignore each other at this stage. Every real matching supplies a choice, which proves the lower bound. If the opposite shape has k cherries then necessarily D(U,k)≤38 at the full root. We will also use D(U,0) with **no** left cherries marked. In this case all left splits, even actual cherries, receive independent fair signs. The same proof applies with i=j=z=0 at every node.

## Generating exactly the shapes within a budget

Let B(n,p,k) be the minimum of D(U,k) over shapes U of size n with p cherries. The one- and two-leaf cases have just the costs above, with p=0 and 1 respectively. At n>2 combine child states (a,p₁,i) and (b,p₂,j) for every admissible z. The parent key and cost are

    (a+b,p₁+p₂,i+j+z),
    B(a,p₁,i)+B(b,p₂,j)+c(a,b,i,j,z).

Store every transition together with this cost, taking their minimum for B. These are exactly the minima for the D recurrence, since the two child shapes are unrestricted given their states. Exchange of children preserves the cost. We take a≤b and, at equality, order the child state pairs (p₁,i),(p₂,j). Shapes are stored with smaller child first, breaking ties lexicographically on the nested tuples.

The routine `fill(n,p,k,L)` returns each shape with D(U,k)≤L in that state and its exact D value. Stop at an unaffordable minimum or a base case. For every transition of cost at most L with fee c, generate left shapes at budget L−c−B(right) and right shapes at L−c−B(left). Combine these lists, keeping sums with fee at most L, then retain the cheapest occurrence of each canonical shape. Any transition realizing a cost ≤L obeys both child budgets. In particular one realizing the true D of every eligible shape is generated, proving exactness by induction. The child ordering by states is used only to avoid testing a transition twice. The combined shape itself is always canonicalized by child shapes.

At n=24 there are 24 unordered pairs of cherry counts p,k with both B(24,p,k) and B(24,k,p) at most 38. Take all pairs of shapes from their two `fill` lists with budget 38, using combinations with replacement for p=k. This gives **394,995** unordered shape pairs. The count is a check on the recurrence. The exclusion uses the actual lists.

## Two stronger inequalities

### Conditioning on the whole root

For each direction T,U, enumerate all colorings of the full T for the root split of U, using its child sizes a,b. Record the numbers i,j of wholly red and wholly blue marked cherries, so z=cherries(T)−i−j. For each such pair use the cheapest actual root charge z+F_A(0) and add D(U₁,i)+D(U₂,j). Minimize over i,j.

For this root computation, `root_profiles` splits the prescribed red count between child trees, the blue counts being determined by their sizes. At a marked cherry it returns the wholly red and blue indicators and an empty list. At a leaf both indicators are zero. Other splits merge the counts and lists, adjoining the determinant. The list reduction is applied separately for each i,j. The routine `root_fees` evaluates the final minimum directly for each key. After imposing the bound in both directions, **200** shape pairs remain.

### Retaining both projected trees

For a current projected marked tree T, the cost D from the first inequality can be strengthened by remembering the full projections. The routine `colors` enumerates the two projections I,J of T onto red and blue labels, together with the coefficient list. Empty projections, singletons and surviving marked cherries have distinct IDs. At a marked cherry the red count determines both projections and there is no fair coefficient. At other internal vertices, split the red count, combine the two red projections and the two blue projections by joining nonempty children, and merge coefficient lists with the current determinant. Joining two singletons creates an unmarked cherry. The number of mixed marked cherries is now

    z=marks(T)−marks(I)−marks(J).

The list reduction is separate for each pair of projections and each additional flag below. With H(T,U) the minimum directional estimate over all matchings of the two trees, this gives

    H(T,U)=min { z+F_A(0)+H(I,U₁)+H(J,U₂) }.

Every matching has one of these colorings. Conversely any matchings of the child projections can be transported to the colored leaf sets by the marked-tree isomorphisms and combined. Expectations add regardless of the signs shared between columns. Base cases for one and two labels have cost zero and one. This proves the recurrence.

At a completed column `choices` groups the projection pairs by i=marks(I), j=marks(J) and sorts by their least column fee. Within a group D(U₁,i)+D(U₂,j) is a common lower bound on the child costs. Hence `directional` may stop a group once the current fee plus this bound cannot improve the best value, and may skip the second child when its bound already suffices. The routine `possible` uses the same tests for feasibility at the given limit, keeping equality. Testing H≤38 in one direction leaves 24 pairs. The reverse test leaves **seven**.

## Forcing a four by six grid

For each of these seven pairs, the program checks that one tree has four subtrees of size six partitioning its leaves and the other has six subtrees of size four doing the same. Call these the rows and columns. Their internal trees may all differ.

Fix a direction with U partitioned into groups of size s and T into groups of size 24/s. Traverse the part of U above its groups. At a split spanning k groups with h in its first child, require that **every** size-k subtree of the current projection of T have h red labels. At the initial split the size-k subtrees are exactly the groups of T. If the test succeeds, each of those groups survives in both child projections with h and k−h labels respectively. Vertices above the groups include at least two of them, and vertices strictly inside a group are smaller. Thus at each further tested split the size condition still identifies the projected groups. Passing at every split means exactly one label per row and column intersection.

The optional flag in `colors` detects a violation at any size-k subtree by logical OR. The routine `violation` computes the minimum directional estimate allowing at least one failure. If the current test fails, use unrestricted child minima. If it passes, require a failure in at least one child and use the unrestricted minimum in the other. At a whole group there are no more tests and the constrained state is impossible. Since the flag is retained throughout the list reduction, the same induction as for H proves this minimum, with values above the sentinel immaterial.

The resulting costs multiplied by 256 are listed below, with the first column using s=4 and the second using s=6.

    s=4    s=6   multiplicity
     9568  10208       1
    10208  10208       1
    10336   9578       1
    10336  10144       3
    10336  10176       1

For every pair, at least one cost exceeds 38·256=9728. Hence G≤38 would force every intersection to have exactly one label.

### Averaging on the grid

The top splits on the left interact only with the four-leaf attachments on the right, and the top splits on the right only with the six-leaf attachments on the left. Indeed top against top vanishes because every intersection has size one, and attachment against attachment sees at most one shared label. The two remaining blocks optimize independently.

Give all top signs on one side independent fair values, and optimize each opposite attachment separately. Each attachment sees a tanglegram with one label per opposite top group. The lower estimate D(U,0) therefore applies, with all the top signs fair, including at top cherries. Sharing top signs between attachments preserves the sum of their expectations. Minimizing over p, the program gives B(4,p,0) at least 3 and B(6,p,0) at least 11/2. Consequently

    G ≥ 6·3 + 4·(11/2) = 40.

This contradicts G≤38 and proves the upper bound for all shape pairs and matchings.

## Controls and dependencies

The program also tests every ordered shape pair and matching from two through six leaves, 51 pairs and 27,104 matchings. It calculates directional scores by explicitly enumerating the noncherry signs. It checks both preliminary inequalities and the minimum H, and compares the budgeted shape generator against direct shape lists at the minimum and full budgets. A separate local computation repeated the seven grid-failure tests with string-encoded projected trees and all coefficient lists, without shifted comparisons.

The checker adapts [my PR 313, desk 2614](https://github.com/woud420/left-to-solve-biology/tree/5c91239b5eb7deb06f29a03e4cbf91cfe348ac8f/evidence/tanglegram-maximum-crossing-number/woud420-10) for projected trees and the grid test, and [my PR 310, desk 2627](https://github.com/woud420/left-to-solve-biology/tree/04b3c5c767fd312c8a6f32c8429e7222b6a80d09/evidence/tanglegram-maximum-crossing-number/woud420-11) for the grouped costs and root test. The earlier free-column and shifted-list methods come from [ajghergich, PR 305](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/305), revision 1258368bf098e20ab1483082d62d6f12b4a76ad9. The new generation by two cherry counts and budget, the complete size-24 exclusion and the common grid argument give the present result.

The signed and cherry arguments build on [PR 128](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/128), [PR 129](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/129), [PR 130](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/130) and [PR 233](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/233). Related grid and attachment results include [PR 184](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/184), [PR 256, desks 1643 and 2043](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/256) and desks 2546 and 2591. The example here was constructed locally by pairing four six-label attachment profiles with three copies of two four-label profiles. Credit for the earlier value 118 belongs to PR 256. Developed with OpenAI Codex. Adapted material is shared under [CC BY-SA 4.0](https://creativecommons.org/licenses/by-sa/4.0/).
