# TKB1 LEDGER (one entry per item, in commit order)

X = a0^2 / (c^4 Lambda) = kappa^2 / (8 pi); kappa = 1/2 needs X = 1/(32 pi), pi-weight -1. Criteria:
`FROZEN_CRITERIA.md` (426d7128b4).

## O1: the coordinating session's observation (spherical screen cancels the 2-D 1/(4 pi))

Script `scripts/verify_o1_sphere.py` (out: `verify_o1_sphere.out`; twin `verify_o1_sphere_MUTATE.out`, exit 1: the
planted degeneracy 2l and the planted pi in the hemisphere count both bit). Known answers K1-K4 reproduced first
(S^2 heat trace 1000.3334 vs R^2/t + 1/3 + t/15 at t = 1e-3; Weyl N = 160000 = R^2 k^2 at kR = 400; 8 pi X = 0.25 at
both footings separately; EQN1 menu sqrt(2/(3n)); flat Dirichlet and periodic Weyl to 2e-3). About 60 MB resident.

Ledger rows checked first: K083, K356 (heat kernels: filter-blind, regulator-dependent), K078 (L4: horizon routes give
G rho r^2 / c^2 = q pi^(+-1), i.e. X even weight), K495 (CFG263), K747 (pi bookkeeping).

Result (net pi-weight of X; kappa = 1/2 needs -1):

| screen | count rule | X | weight |
|---|---|---|---|
| horizon sphere radius R | N modes below k = a0/c^2 (Weyl, and exact: count to level l is (l+1)^2) | N/3; l(l+1)/3 | 0 |
| horizon sphere | k = 2 pi a0 / c^2 | N/(12 pi^2) | -2 |
| sphere of radius L0 | k^2 = alpha Lambda | alpha/N | 0 |
| square of side L0 | Weyl area term, k^2 = alpha Lambda | alpha/(4 pi N) | **-1** |
| square / torus of side L0 | exact Dirichlet / periodic threshold m^2 + n^2 = r | alpha/(pi^2 r); alpha/(4 pi^2 r) | -2 |
| hemisphere radius R | Weyl (exact count l(l+1)/2) | 2N/3 | 0 |
| disc radius L0 / disc radius R | Weyl | alpha/(4N); 4N/3 | 0 |
| square of side R | Weyl, k = a0/c^2 | 4 pi N / 3 | +1 |
| area n A_dS | Weyl, k = a0/c^2 | N/(3n) | 0 |
| area rule L0^2 = n A_dS (no counting; EQN1's area form) | - | 1/(12 pi n) | **-1** |

**O1: SURVIVES WITH AMENDMENT.** On the spherical horizon (and the hemisphere, and any disc) the screen's own pi
cancels the 2-D 1/(4 pi) exactly: weight 0, the wrong parity, confirmed on the exact spectrum, not only the Weyl term.
Amendment: the single 1/pi survives only when the screen's area is a pi-free multiple of L0^2 (a square or other
polygon of side c^2 / a0), and then only in the Weyl (asymptotic) term: the exact square and torus spectra put pi^2
into every threshold (weight -2). The one other weight -1 row is EQN1's area rule itself, where the pi is the horizon
area's, not a loop's. So the parity is set by a shape choice (polygon vs round), not by the 2-D measure.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
