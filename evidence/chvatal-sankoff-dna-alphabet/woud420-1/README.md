# Four-letter LCS via gapped score profiles

For two independent length-$n$ words of uniform independent letters on a common four-symbol alphabet, let $L_n$ denote the length of a longest common subsequence. This certificate gives

$$
\gamma_4=\lim_{n\to\infty} \mathbb{E}L_n/n < 6743/10000 .
$$

The program returns the closed enclosure $[0,6743/10000]$. The lower endpoint is trivial. The strict comparison comes from the last integer test. This leaves the value of the constant open.

Run `python3 -I run.py` with Python 3.12 and NumPy 2.2.6. There are no inputs. The code constructs and verifies a finite weighted cover. The construction is heuristic. It can fail without printing a result. All inequalities needed from a successful run are checked in integer arithmetic.

## What changes

The cover stores an ordered subsequence of each recent history, with an exact contiguous part of length three. A label can discard an **interior** symbol at which the stored score has zero drop. The remaining older letters can still be used for future matches. This gives many more choices for a small state that can cover a transition. Each interior deletion used in the cover has an explicit witness. Repeated applications can leave several gaps in the physical word.

A second change uses all 15 equality patterns of a four-letter window as charges in a Jensen inequality. A third allocates the state budget using both estimated incoming weight and an estimate of the cost of forgetting the oldest retained symbol. These changes work together because the three newest symbols suffice for the charge, but some older symbols can still matter for excluding a step.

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

**Project.** One may always discard an oldest tail. In addition one may omit any stored position $j\ge3$ with $d_j=0$, removing its letter and its drop together. The first three indices are unchanged. For every retained letter the sum of drops through that letter stays the same, so its certified lower bound immediately before that physical occurrence is unchanged. This is precisely the invariant above. The code allows at most one interior omission per transition, followed by independent tail cuts retaining three to nine letters on each side. These operations are applied after the exclusion test. This proves by induction that each required path admits the selected transitions.

**Count the labels.** Each projection uses one permutation on both profiles. Start with the physical naming at 000 and compose with each permutation to keep track of the current names. Every equality test, exclusion set union and pattern charge is preserved. From the starting state and a label sequence one can reconstruct the physical letters uniquely by inverting the successive namings, including names that had disappeared from the stored profiles. No exchange of the two arms occurs. Operations and their four letter choices have separate columns even when they lead to the same state.

## 3. Finite weighted matrix

For a new letter let $s$ be the equality pattern of that letter and the preceding three in its own word, newest first. Number letters by order of first appearance in this list. The following integers give the costs $c_s$ in millionths.

| Pattern | 0000 | 0001 | 0010 | 0011 | 0012 |
|---|---:|---:|---:|---:|---:|
| Cost |192246|183704|178171|172473|172716|
| Pattern |0100|0101|0102|0110|0111|
| Cost |168007|164708|162877|158568|153605|
| Pattern |0112|0120|0121|0122|0123|
| Cost |153977|160168|153597|153871|154511|

Use $A=3607/1000$. Each single step has weight $c_s$ and M has weight $A c_s c_t$ with the two corresponding patterns. Let $B$ sum these weights by source and target. The program constructs a strictly positive integer column $v$ and demands $Bv<v$ entrywise. Then the total weight of paths of any fixed length from the root is at most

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

For $p/q=6743/10000$ the program checks exactly

$$
 A^{32p}\left(\prod_s(4c_s)^{f_s/4}\right)^q>1 .
$$

The counts are multiples of four. Since $A>1$ this proves the strict upper bound.

## 5. What the checker verifies

* A profile word uses two bits per letter with a leading marker 1, the newest letter at the low end. The nine low bits of each packed arm hold the drops, newest first. The two arms occupy separate 32-bit halves.
* `local_checks` tests the local backtrack and monotonicity rules, every pair of nine-bit drop and equality masks against a direct integer DP recurrence, every zero-drop omission through length ten, free-prefix sets, all 24 permutations on all stored words, and pattern multiplicities. These finite implications support the induction in Section 2.
* `verify_cover` checks the root and every state. It enumerates all 12 labeled choices from every row, validates the exact gates and charges, checks the recorded zero omission if present and reconstructs the two cuts and simultaneous permutation to compare the entire target. An absent edge has code 255 and points to a sentinel outside the graph. The verifier uses no search hash table.
* `certify` rounds each rational edge weight **up** to a multiple of $10^{-9}$. With $v_i\le2^{31}$ it checks that the largest sum of twelve scaled products and the largest right side are below $2^{63}$. All terms are nonnegative. It demands a strictly positive integer difference at every row. The final power comparison uses unbounded rational arithmetic.

The search starts from the length-three profiles. It groups proposed additions by destination and ranks them using estimated left and right weights discounted for the number of drops, length, repeats of the oldest symbol and availability on the opposite side. It compares projections using provisional continuation costs. Hashing uses multiplication modulo $2^{64}$ only in this search. The guide charges, floating-point vectors and rankings are disposable. Differences in the generated cover cannot bypass verification.

## Prior work

The weighted path count is in the tradition of Dančík–Paterson and [Lueker](https://doi.org/10.1145/1516512.1516519). The one-letter walk and final-match restriction follow [Kirschenman](https://github.com/willk30/optimization-certificates/tree/ab5bedb47f8814abfc041291aa6f8dc27ed3b259/c31b-upper). I used [mkahugu, PR 234](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/234), [thatoneguy006, note 1762](https://lefttosolve.com/api/desk/board?problem=chvatal-sankoff-dna-alphabet&since=1761), and especially [evnsnclr, candidate 1883](https://github.com/evnsnclr/left-to-solve-biology/tree/5a0c4e570f25398a02bd4718942b84abaff73dcf/evidence/chvatal-sankoff-dna-alphabet/evnsnclr-1) and handoff 1899 for the lower-profile invariant, repeat charges, Jensen step, simultaneous relabeling and adaptive NumPy search design. The interior omission argument, its witnesses, full four-letter pattern costs and loss-sensitive growth rule are the changes here.
