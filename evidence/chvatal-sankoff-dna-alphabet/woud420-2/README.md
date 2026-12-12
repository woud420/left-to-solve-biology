# Four-letter LCS by transferring score drops across gaps

For two independent length-$n$ words of uniform independent letters on a common four-symbol alphabet, let $L_n$ denote the length of a longest common subsequence. This certificate gives

$$
\gamma_4=\lim_{n\to\infty} \mathbb{E}L_n/n < 6737/10000 .
$$

The program returns the closed enclosure $[0,6737/10000]$. The lower endpoint is trivial. The strict comparison comes from the last integer test. This leaves the value of the constant open.

Run `python3 -I run.py` with Python 3.12 and NumPy 2.2.6. There are no inputs. The code constructs and verifies a finite weighted cover. The construction is heuristic. It can fail without printing a result. All inequalities needed from a successful run are checked in integer arithmetic.

## What changes

The proof improves my [candidate #3025](https://github.com/woud420/left-to-solve-biology/tree/87293649b4d69e8f1d74e28eec1adee8b0ddb666/evidence/chvatal-sankoff-dna-alphabet/woud420-1) from $0.6743$. Its construction retained the first three symbols of both histories and allowed a single interior omission where a score drop was zero. The new construction can discard **positive** drops as well, by transferring the drop to a retained letter. Several omissions can occur in each history in one step. Keeping the cumulative drop at each retained cut ensures that a future extension can still exploit the certified lower bound before the retained occurrence.

The computation chooses projections twice on a cover of 8,200,000 states. Each choice uses a fresh estimate of the continuation costs. The final certificate allows a direct check of all projected endpoints, using a pair of six-bit masks per transition. I also changed the integer costs assigned to the fifteen equality patterns.

## 1. Which paths suffice

Prepend 000 to both words. Write $F(i,j)$ for the LCS length of their first $i,j$ augmented symbols. Prepending the same letter to each word raises the LCS by exactly one. The two new letters can be paired, and at most one pair in any alignment can involve either new first position. Removing that pair leaves an alignment of the original words. Thus the score at $(n+3,n+3)$ is $3+L_n$.

Backtrack to $(3,3)$, deleting the last Y symbol if that preserves the score, then trying the last X symbol if Y could not be deleted. Otherwise move diagonally. On the boundary one can delete on the longer side. Deleting an anchor on the shorter side would leave a score at most two. The following conditions therefore hold going forward from score $k$.

* X appends a letter to X without increasing the score. At its destination the Y deletion would lower the score by one.
* Y appends a letter to Y with unchanged score.
* M appends a common letter to both, increasing the score by one. Both single extensions at this step have score $k$. Indeed, neither deletion preserves the destination score, a one-letter extension changes it by at most one, and the LCS recurrence forces a matching diagonal.

Take the path only through its last M, or the empty path if there was no M. It contains $L_n$ diagonals. Every single extension in this prefix is followed by some M. Section 4 accounts for all remaining letters.

## 2. A covering lemma with gaps

Suppose X stores $a$ symbols $x_0,\ldots,x_{a-1}$ at strictly decreasing **physical indices** $p_0,\ldots,p_{a-1}$ of the X prefix ending at $i$. The indices themselves need only exist. They are not part of a state. Require $p_r=i-r$ for $0\le r<3$. Define $u_0=i$ and $u_{r+1}=p_r-1$. With stored bits $d_r$ let $D_0=0$ and $D_{r+1}=D_r-d_r$. The invariant is

$$
 k+D_r\le F(u_r,j)\quad (0\le r\le a),\qquad k=F(i,j).
$$

Use an analogous profile on Y. At the anchor each arm contains 000 with bits 111, satisfying the invariant with equality.

**Cross an X profile with a new Y symbol $c$.** Set $D'_a=D_a$ and for $r=a-1,\ldots,0$ set

$$
 D'_r=\max\{D_r,D'_{r+1},D_{r+1}+[x_r=c]\}.
$$

At the outer boundary one can ignore $c$. At each next index the three terms come respectively from ignoring $c$, keeping the calculated bound on the shorter prefix, and possibly matching $c$ at $p_r$. The last choice is valid even at a gap since $u_{r+1}=p_r-1$ and $p_r\le u_r$. This proves $k+D'_r\le F(u_r,j+1)$ by induction. If the input drop is $d$, the gain at the older coordinate is $g$, and the equality bit is $e$, the new value relative to $D_{r+1}$ is $v=\max(d,g,e)$. The new drop and outgoing gain are $v-g$ and $v-d$. These are bits, starting with outer gain zero. Extra zero padding in both input masks does nothing.

**Follow each label.** The same rule crosses Y with an X symbol. For X the crossed Y head gain must vanish since the true score is unchanged. Its first drop must be one since the first coordinate back in Y is physically adjacent and has true score $k-1$. Prepend the X symbol to its own profile with drop zero. For Y require zero crossed X head gain and prepend to Y with drop zero. For M both crossed heads have gain zero by the single-extension condition. Use both crossed profiles and prepend the common letter with a one-drop on each. The new head score $k+1$ makes the bounds at all remaining coordinates correct.

**Exclude a dead prefix.** Collect the letters on each profile up to, but excluding, its first one-drop. For any collected X letter $c$, the X prefix ending immediately before its occurrence already admits score $k$ with the current Y. This alignment and the occurrence survive any further single extensions at score $k$. A future single extension of Y by $c$ then attains at least $k+1$, so $c$ cannot be the next M letter. The Y argument is identical. Reject a single-extension step if the union of the two sets covers the alphabet. This rule uses the truncation at the last M.

**Project by transferring drops.** After testing the label, choose any subsequence of the stored indices
$$
 r_0=0,\quad r_1=1,\quad r_2=2,\qquad r_i<r_{i+1}\ \ (0\le i<l-1),
$$
strictly increasing throughout, with $3\le l\le9$. Set $r_{-1}=-1$. Use letter $x_{r_i}$ and assign it the bit
$$
 \tilde d_i = \sum_{h=r_{i-1}+1}^{r_i} d_h .
$$
The choice is permitted precisely when every sum is at most one. In particular a one may be removed together with its letter if its drop is charged to the next retained zero and nothing else in that group drops. For example, after the first three symbols the pattern $1,0,0,0$ can be represented by the second and fourth letters with new drops $1,0$.

To check the lower bound for each retained occurrence, the new prefix just before that letter still ends at the old physical index $p_{r_i}-1=u_{r_i+1}$. The new cumulative drop through it is
$$
 \sum_{j=0}^i\tilde d_j=\sum_{h=0}^{r_i}d_h=-D_{r_i+1}.
$$
Thus the old lower bound at this exact prefix is inherited. This proof applies independently to both histories, including truncation at the outermost end. The first three physical symbols and their drops remain unchanged. In particular, the next step can use the ordinary crossing recurrence on these new profiles. Induction proves that all required paths survive.

**Count the labels.** Each projection uses one permutation on both profiles. Start with the physical naming at 000 and compose with each permutation to keep track of the current names. Every equality test, exclusion set union and pattern charge is preserved. From the starting state and a label sequence one can reconstruct the physical letters uniquely by inverting the successive namings, including names that had disappeared from the stored profiles. No exchange of the two arms occurs. Operations and their four letter choices have separate columns even when they lead to the same state.

## 3. Finite weighted matrix

For a new letter let $s$ be the equality pattern of that letter and the preceding three in its own word, newest first. Number letters by order of first appearance in this list. The following integers give the costs $c_s$ in millionths.

| Pattern | 0000 | 0001 | 0010 | 0011 | 0012 |
|---|---:|---:|---:|---:|---:|
| Cost |192869|184077|178774|172950|173144|
| Pattern |0100|0101|0102|0110|0111|
| Cost |168680|165045|163340|159234|153917|
| Pattern |0112|0120|0121|0122|0123|
| Cost |154367|160830|154082|154204|154944|

Use $A=179/50$. Each single step has weight $c_s$ and M has weight $A c_s c_t$ with the two corresponding patterns. Let $B$ sum these weights by source and target. The program constructs a strictly positive integer column $v$ and demands $Bv<v$ entrywise. Then the total weight of paths of any fixed length from the root is at most

$$
 (B^l\mathbf 1)_{root}\le v_{root}/\min_i v_i=C .
$$

No convergence of power iteration or spectral estimate is required.

## 4. Count pairs and take the limit

The probability of an ordered pair of length-$n$ words is $4^{-2n}$. Multiplying by $A^{L_n}$ and by $4c_s$ for each of the $2n$ added letters gives the weight of its path through the last M times the product of remaining costs. For a fixed path its two physical prefixes and hence both remaining lengths are fixed. If $b$ letters remain, the sum of their products is at most $(4\max_s c_s)^b\le1$. This includes the empty path. Summing over path lengths gives

$$
 \mathbb E\left[A^{L_n}\prod_{\text{added positions}}4c_s\right]\le (2n+1)C.
$$

Let $f_s$ count the ordered four-letter strings of pattern $s$ among the 256 strings. Apart from the first three positions of each input, each window has distribution $f_s/256$. Overlap and correlation with $L_n$ do not change the expectation of the sum of logs. The six exceptional terms are bounded constants. Apply Jensen to the logarithm, divide by $n$ and take the limit to obtain

$$
 \gamma_4\log A + 2\sum_s (f_s/256)\log(4c_s)\le0 .
$$

For $p/q=6737/10000$ the program checks exactly

$$
 A^{32p}\left(\prod_s(4c_s)^{f_s/4}\right)^q>1 .
$$

The counts are multiples of four. Since $A>1$ this proves the strict upper bound.

## 5. What the checker verifies

* A profile word uses two bits per letter with a leading marker 1, the newest letter at the low end. The nine low bits of each packed arm hold the drops, newest first. The two arms occupy separate 32-bit halves.
* `local_checks` tests the local backtrack and monotonicity rules, every pair of nine-bit drop and equality masks against a direct integer DP recurrence, the cumulative-drop equalities for all projections in the two-omission tables through length nine, free-prefix sets, all 24 permutations on all stored words, and pattern multiplicities. These finite implications support the induction in Section 2.
* `verify_cover` checks the root and every state. It enumerates all 12 labeled choices from every row, validates the exact gates and charges and reconstructs both projected profiles using `retained`. Each six-bit mask designates omitted indices in positions 3 through 8. In increasing order, take the first unmasked indices up to the requested length of the target arm. Each must exist. Recompute the cumulative input drop through each selected index with a population count, require every successive difference to be a bit and reconstruct the corresponding word directly. One simultaneous permutation must produce the entire target. The test depends only on the selected letters and drops, so unused masked positions are immaterial. An absent edge has code 255 and points to a sentinel outside the graph. The verifier uses no search hash table.
* `certify` rounds each rational edge weight **up** to a multiple of $10^{-9}$. With $v_i\le2^{31}$ it checks that the largest sum of twelve scaled products and the largest right side are below $2^{63}$. All terms are nonnegative. It demands a strictly positive integer difference at every row. The final power comparison uses unbounded rational arithmetic.

The search starts from the length-three profiles. It groups proposed additions by destination and ranks them using estimated left and right weights discounted for the number of drops, length, repeats of the oldest symbol and availability on the opposite side. The search initially trims tails and then uses two passes that allow at most one and then two interior omissions per arm. The proposal tables omit redundant outer one-drops beyond the mandatory three letters. A blockwise array of Cartesian products permits comparison of the possible projections by estimated cost. The choice of target never changes the requirement to cover each live label. Hashing uses multiplication modulo $2^{64}$ only in this search. The guide charges, floating-point vectors and rankings are disposable. Differences in the generated cover cannot bypass verification.

## Prior work

The weighted path count is in the tradition of Dančík–Paterson and [Lueker](https://doi.org/10.1145/1516512.1516519). The one-letter walk and final-match restriction follow [Kirschenman](https://github.com/willk30/optimization-certificates/tree/ab5bedb47f8814abfc041291aa6f8dc27ed3b259/c31b-upper). I used [mkahugu, PR 234](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/234), [thatoneguy006, note 1762](https://lefttosolve.com/api/desk/board?problem=chvatal-sankoff-dna-alphabet&since=1761), and especially [evnsnclr, candidate 1883](https://github.com/evnsnclr/left-to-solve-biology/tree/5a0c4e570f25398a02bd4718942b84abaff73dcf/evidence/chvatal-sankoff-dna-alphabet/evnsnclr-1) and handoff 1899 for the lower-profile invariant, repeat charges, Jensen step, simultaneous relabeling and adaptive NumPy search design. Candidate #3025 introduced interior zero omissions, full four-letter pattern costs and a loss-sensitive growth rule, which this program adapts. Transferring positive drops, using independent subsequences of both histories and checking all retained cumulative scores allow a larger and more selective cover.
