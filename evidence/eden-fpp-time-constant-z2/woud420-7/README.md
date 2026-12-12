# Two paired layers for axial exponential first-passage percolation

I obtain an upper bound of **439177385223 / 10¹²** on the axial time constant μ of undirected rate-one exponential edge times on the square lattice. The lower endpoint 0.30 is the published bound of [Alm and Parviainen](https://doi.org/10.1017/S0963548302005266). Only the upper endpoint is new.

This builds on the adaptive strip method of woud420-6 (desk #1199), the moving windows in PRs [47](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/47), [203](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/203), [208](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/208) and [241](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/241), and in particular Jerry1-cell's [desk notes #1960–1965](https://lefttosolve.com/api/desk/board?problem=eden-fpp-time-constant-z2). Those notes gave the periodic representative argument, pairing of front sites, adaptive depth, reflected restarts and advance-time potential, with upper endpoint 0.440185598601. The new rule carries pairs **one layer behind the front** even after the next advance, retains a third or fourth site for a lone leader, and pays for that history with a second run constraint and a narrower condition on the fifth column.

## A growth process inside the lattice

Give each directed nearest-neighbor edge its own independent Poisson process of rate one. A ring from an occupied vertex adds its neighbor. This has the law of the undirected exponential exploration. In that exploration we can reveal the waiting time of an undirected edge when its first endpoint is reached. Memorylessness leaves independent rate-one clocks on the boundary, one per edge, exactly the outward arrows in this construction. The total rate after k additions is at most 4(k+1), so there is no explosion.

Use a cylinder with 11 row labels. For every retained site keep one actual occupied vertex with the indicated horizontal coordinate and the indicated height modulo 11. For an arrow out of this site use the corresponding directed edge from its actual representative. The reached lattice vertex represents the new site, even if already occupied. Projected neighbors need not have adjacent representatives. Distinct arrows from the retained set are distinct directed edges in the plane. Pruning discards representatives only. The strong Markov property gives independent fresh waits on the selected edges, also when an edge is reused. Thus every update can be realized inside the original process.

Let X be the highest occupied column among retained sites. Call X minus a site's column its lag. Initialize with two successive east arrows from the origin, retaining the three sites along this path. This costs mean two and puts X at two. At each step insert the target, recompute X, and apply the following rules. Ignore moves leaving the list unchanged. The phase is determined from the unpruned list.

* MANY means at least two rows have lag zero. Keep lags through three. In each row keep only the smallest lag, plus lag one if present in a row of lag zero.
* ONE means a single row has lag zero and at least one other row has lag one. Keep lags through three. In addition to the MANY rule, keep lag two if present in a row whose smallest lag is zero or one.
* GAP means a single row has lag zero and all other rows are empty or start at lag two or higher. Keep lags through four. In addition to the ONE rule, retain lag three if present in the leader.

A new leading column can only be reached via an east arrow out of a leader. It shifts old lags up one before pruning, leaving a unique leader with its predecessor. In GAP this leader always has lags 0,1,2. Indeed an advance to GAP was from a single leader already carrying 0 and 1. Internal moves cannot create GAP from another phase. Initialization satisfies this property.

## The finite state space

An anchor is row zero. For a single leader anchor it there. In MANY anchor any row carrying 0 and 1. List the ten other rows in cyclic order, least significant digit first. Within a table entry below, adjacent characters denote separate lags.

| Phase | Non-anchor digits, in increasing order | Anchor options |
|---|---|---|
| GAP | empty, 4, 3, 2 | 012, 0123 |
| ONE | empty, 3, 2, 1, 12 | 01, 012 |
| MANY | empty, 3, 2, 1, 0, 01 | 01 |

The extra anchor bit in GAP or ONE occupies the next place above the ten digits. Reflection reverses the ten digits. In MANY, rotations and reflections taking any paired leader to row zero are allowed. The code selects the smallest such word and indexes all its variants together. The sentinel address for invalid anchors exceeds every legal address. Relabeling for lookup changes no actual representative.

In MANY each cyclic run of leaders contains a pair 01. A new leader created horizontally carries its predecessor, and a vertical arrival joins a run. Previously paired leaders stay paired between advances. In ONE every run of rows starting at lag one that **does not touch the anchor** contains a pair 12. After an advance from MANY this follows from the previous run invariant, since deleting the winner can only split its own run into parts touching the anchor. On entering ONE from GAP a horizontal arrival produces a pair and a vertical arrival touches the anchor. Subsequent new lag-one rows either are paired or extend a run. These arguments also guarantee an anchor exists.

The admissibility scan excludes a run of unpaired digits bounded by gaps on both sides. It requires a second leader in MANY and a non-anchor lag-one row in ONE. All other allowed words are kept even if some are unreachable. The phase counts in table order are 1,049,600, 4,452,252 and 4,790,119. Each internal move strictly increases phase in the order GAP, ONE, MANY or increases the digit sum including the anchor within that phase. These sums have 32, 39 and 47 levels respectively. There are at most 117 internal moves between advances.

## Computing the transition multisets

Each bit k in a mask denotes lag k. For each absent bit, the two neighboring row masks and two one-bit shifts of the current row count every incoming arrow once. A local insertion keeps the smallest lag and applicable backing bits. Slots 0 through 6 of the local table change a single digit. Slots 7 and 8 enter ONE with digit 3 or 4. Slots 9 and 10 enter MANY with digit 4 or 5. On changing phase, a GAP non-anchor digit x becomes max(x−1,0) before the arrival is applied. A ONE digit becomes min(x,3) in MANY. The old anchor retains a triple entering ONE from GAP and a pair entering MANY.

On an advance from MANY, rotate the winner to the anchor. The other digits become max(x−1,0) in ONE and the winner has a triple exactly when it was paired. From ONE the new GAP digits are min(x,3), and the leader carries four sites exactly when it had a triple. From GAP use max(x−1,0) and a four-site leader. The code counts all outgoing arrows of one representative, including multiplicities when targets coincide. There are 238,036,138 effective arrows including 24,520,841 advances.

## Integer certificate

Set S = 10¹². For each state s, write I and A for the multisets of internal and advancing successors and d for their combined size. The program constructs integer arrays V and W and directly verifies

    d W(s) ≥ S + sum_{t in I} W(t) + sum_{t in A} V(t),
    W(s) − V(s) ≤ 439177385223.

Sixty relative-value sweeps with upward integer division produce a proposal. The final inequalities alone suffice. All advances have at least one available arrow in total. The mean wait is 1/d and each individual arrow is next with probability 1/d. Induction down the rank order therefore bounds the expected time to the next advance plus V of the new state divided by S by W(s)/S. Telescoping over a block of n columns, n ≥ 2, bounds its mean time by

    C(n) = 2 + (n−2) 439177385223/S + (max V − min V)/S.

Digits, multiplicities per local slot and ranks fit signed bytes. All rotated words are below 6¹¹. All indices, per-block prefix sums and degrees fit signed 32 bits. There are at most 3·11 retained sites, so d ≤ 132. Each sweep starts with |V| ≤ 10S, checked. Over 118 levels the absolute bound grows by at most S+1 per level. Thus 132(10S+118(S+1))+S+132 bounds each accumulation including ceiling adjustment. Even doubling this is below 2⁶³. Final products and differences use signed 64-bit integers. No approximation to a stationary distribution or numerical convergence test enters the bound.

## Closing the path

Repeat a block of n columns k times. Restart at the reached leader alone and choose a fresh fair vertical reflection each time. Translation invariance and the strong Markov property make the height increments independent, identically distributed and centered. Each new representative differs from its parent by one edge, so within a block the absolute displacement is at most 2+118(n−2). Consequently the final height Y satisfies E|Y| ≤ 118n√k. At the end, follow vertical arrows back to height zero with conditional expected additional time |Y|. All these vertices belong to full growth. By subadditivity,

    kn μ ≤ E T(0,(kn,0)) ≤ k C(n) + 118n√k.

Send k to infinity for fixed n, then n to infinity. This proves the claimed upper bound.
