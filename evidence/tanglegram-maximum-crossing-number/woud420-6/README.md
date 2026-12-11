# A 1,024-leaf tanglegram with exactly 260,672 minimum crossings

This explicit witness proves \(\gamma(1024)\ge260672\), where \(\gamma\) is the largest minimum crossing number among tanglegrams of that size. The value is the exact minimum for the constructed witness. It improves the 260,096-crossing product witness of PR #184 and the value 260,640 obtained by applying the ordinary digital construction of candidate #384 at this size. [Problem](https://lefttosolve.com/biology/p/tanglegram-maximum-crossing-number) · [Product witness, PR #184](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/184) · [Digital construction, #384](https://github.com/NickPlaysCrypto/left-to-solve-biology/tree/8f6548655029f8d2e504127dc35964ed347ac969/evidence/tanglegram-maximum-crossing-number/NickPlaysCrypto-1).

## Matching and the two modified blocks

Both trees are the complete binary tree of depth ten, with leaves in binary order. For a fixed left label \(x\), generate the right label \(y\) from its most significant bit onward. For position \(t+1\) of \(y\), let \(k=9-t\), let \(p\) be the first \(k\) bits of \(x\), and let \(q\) be the first \(t\) bits of \(y\). Set \(y_{t+1}=x_{k+1}\mathbin{\mathrm{xor}}h(p,q)\). Index each sign block by the shorter prefix on the rows and the longer prefix on the columns, transposing when needed. The word in a column records the bits \(h\) for every row of that column.

For blocks with one, two or four rows, cycle over all sign columns with positive first entry. For the eight-row block, concatenate the order-eight Walsh–Hadamard columns with each column sign word shifted by an exclusive OR with one of \(0,2,4,6,8,10,12,14\). For the sixteen-row block concatenate two copies of the Walsh–Hadamard columns, with exclusive OR offsets \(0,6\). A word records signs by bit, with zero positive and one negative. The offsets were chosen by searching the exact maxima of candidate block designs. The checker verifies the resulting blocks directly.

The encoding always gives a bijective matching. Given \(k\) left-prefix bits and \(10-k\) right-prefix bits, recover the other left bits in order using the last given right bit, then the preceding one, continuing to the first. Thus prefix pairs of lengths summing to ten identify exactly one match.

## Exact crossing certificate

Each pair of matching edges contributes its relative-order sign to the entry for its two lowest common ancestors. Its sign changes precisely on flipping either ancestor. For prefix lengths summing to at most eight the four child boxes have equal populations, so the signed sum at that entry vanishes. For lengths summing to ten or more there is at most one match in the parent box, so there is no pair. For lengths summing to nine there are exactly two matches in opposite child corners. The sign is the selected diagonal bit \(h\). The checker rebuilds every signed entry directly from the 523,776 pairs and checks these identities.

The nonzero entries thus form ten independent blocks. With row signs fixed, each column sign can be optimized separately, giving the sum of absolute column sums. A common inversion of all row signs preserves this value, so the checker fixes the first row positive and enumerates the rest. The ten exact maxima are
\[
512,\ 256,\ 192,\ 144,\ 112,\ 112,\ 144,\ 192,\ 256,\ 512.
\]
Their sum is 2,432. Agreement minus disagreement at the optimal layout is this sum, so the exact minimum crossing count is \((523776-2432)/2=260672\).

Run python3 -I run.py with Python 3.12 to construct the matching and check the result. It uses exact integers and the standard library only.
