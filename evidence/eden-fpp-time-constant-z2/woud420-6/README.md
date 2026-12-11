# Improved two-sided bound for the axial Eden time constant

For independent mean-one exponential edge times on the square lattice, the checker gives **0.328260 ≤ μ(e₁) ≤ 0.458225**. The lower certificate strengthens retiredrats' independently replayed lower endpoint 0.32776. The upper certificate sharpens candidate #1068 on the same finite-state inventory by validating a potential with a larger minimum drift. Both checks use rational or integer arithmetic to validate the proposed bounds. [Preceding lower certificate #1140](https://github.com/retiredrats/left-to-solve-biology/tree/2a76f303beaea7b5f7a7774cdb8e737bc705b0bb/evidence/eden-fpp-time-constant-z2/retiredrats-1) · [Adaptive policy #1068](https://github.com/woud420/left-to-solve-biology/tree/27948879ac63d1d92a54a41ca7d02b96e1f5d616/evidence/eden-fpp-time-constant-z2/woud420-4)

## Sharper envelope for longer contacts

The predecessor associates a long gap between consecutive contacts with a common neighbor to a two-spoke tail \(e^{-S}(1+S)\), where \(S\) is the elapsed time of the gap. Its joint bound also permits this factor when the long gap meets consecutive short turns. In a fifteen-edge window we retain the predecessor's contact, detour and chord allocations. The change here is to use the bound
\[
(1+S)e^{-S}\le C e^{-S/2},\qquad C=\frac{607}{500},
\]
on selected gaps. The derivative of \((1+S)e^{-S/2}\) gives its maximum \(2e^{-1/2}\) at \(S=1\). Positive terms of the exponential series verify \(2e^{-1/2}<C\).

For a long gap of \(d\) edges whose endpoints both fit into at least four central-edge windows, each counted edge of time \(\tau\) pays \(e^{-\tau/2}\). With a fifteen-step window and its central edge there are \(\min(d,16-d)\) possible central positions. Thus the new envelope is used on the even lengths 4, 6, 8, 10 and 12. A length-14 gap keeps the predecessor's factors \(e^{-\tau}(1+\tau)\). One factor \(C\) is paid at the earliest possible central position. If the endpoints have path indices \(i<j\), that position is \(\max(i,j-8)\). The code detects it when the left contact is the central edge's left endpoint or the right contact is the window's last vertex. The sum of the counted edge times is at most the full gap time. At the initial path boundary any missed factors \(C\) belong only to gaps already active at the first fully visible central edge, and their number is uniformly bounded by the number of possible center contacts on its left. These factors contribute only a path-length-independent constant. The terminal boundary only removes edge penalties.

For a center elsewhere on the path, the predecessor assigns each counted edge time to a chord with one endpoint outside the window. Its charge \(e^{-\tau}\) is at most the modified charge \(e^{-\tau/2}\), so the same proof of disjoint chord allocations applies. Any factor \(C\) charged for these cases increases the bound and is harmless. For an external center, full-gap components, the short-turn chain bounds and the disjoint spoke argument are those of the predecessor.

The envelope changes the moment integrals by adding half the count of selected gaps to the exponential rate and multiplying by \(C\) for each newly active gap. All moments are evaluated exactly as factorials divided by powers of rational rates. At \(x=269/100,\ \theta=6029/2000\), an independently rounded integer potential gives a strict transfer inequality on 28,874,691 rows. Consequently the first-passage lower bound is at least \(\log(x)/\theta\). A rational lower sum for the logarithm exceeds the stated \(0.328260\).

## Upper bound and replay

The upper proof is the same finite-state adaptive recentering calculation in #1068. It verifies the integer drift over the full reachable inventory of 15,319,007 states. It uses only admissible shifts to retain both the nesting and reflection properties of the finite strip.

Run python3 -I run.py with NumPy. The first stage computes the revised transfer moments from scratch; the second verifies the finite-state drift. The only data used are the mathematical rules in the checker.
