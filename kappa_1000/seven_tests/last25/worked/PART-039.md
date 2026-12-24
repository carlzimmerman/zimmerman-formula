# PART-039, Rank mismatch leaves energy that nothing removes: DEAD
Charge that sits on the flat direction pulls itself together at every density, and the baryon-like charge does not sit there at all.

**The chain** (Intriligator, Seiberg, Shih, hep-th/0602239; formulas looked up in the paper).
- W = h Tr(q F q') - h mu^2 Tr F, F an N_f x N_f matrix, q of rank N < N_f. Not all F-terms can vanish: V_min = (N_f - N) h^2 mu^4 > 0.
- The flat block F_0 gets, at one loop, m^2 = N h^4 mu^2 (log 4 - 1)/(8 pi^2). For N = 1 the number is 0.004892. The program finds it again from the masses in the loop (3.090267 against 3.090355 in units h^4 mu^4/(64 pi^2)).

**Quick kills.**
1. *The constant.* Rigid supersymmetry does forbid an added constant. Gravity does not keep that: V = |F|^2 - 3 |W_0|^2/M^2 (textbook, from memory), and W_0 is free. The zero is lost just where the number must meet G. Step 1 holds only with gravity off.
2. *Who carries the charge (step 3).* The baryon-like symmetry that survives leaves F_0 neutral: F has baryon number 0, and F_0 lies wholly in the block that this symmetry treats alike. Its lightest carriers are the massless Goldstone fields between the two blocks (the paper's rho). A charge carried by massless fields is not cold, and their stiffness is not the one-loop number.

**Repair tried.** One charge does live on the flat direction: the R-charge, which turns the phase of F_0 = X. The one-loop mass then is its rest energy, and nothing is chosen. So the calculation can be finished.
- With u = |X|^2 and turning rate w: n = 2 w u, w^2 = dV/du, energy E = w^2 u + V, pressure = u dV/du - V (V counted from the vacuum).
- V(u) starts as m^2 u and flattens to a logarithm. So the pressure is **negative** at every density. The program gives it from this formula and from E(n) itself, equal in all digits shown.
- Energy per charge falls: 0.9956 of the rest mass at n = 0.11, 0.7730 at n = 6.44, 0.2198 at n = 71.1 (n in the program's units). The charge gathers into lumps (Q-balls). Step 4, "its push is their one-loop stiffness", is false: the stiffness is a pull.

Joining the charge to a gauge field would give a push, but with a new free coupling, and one that is not the one-loop number.

**The number.** The sector knows no G, so it names no pull a0 by itself. The kindest scale is a0 = m_X c^2 in units of 1/length. Then kappa = 0.3507 h M/mu, M the reduced Planck mass, and rho_DE = h^2 mu^4 fixes only one of h and mu.
- h = 1: kappa = 3.81e+29 / 3.15e+29 (canonical / alt).
- kappa = 1/2 needs h = 1.2e-20, put in by hand.

**Second reading.** Any other power of h, or N flat directions instead of one, gives another number. Nothing decides.

**The large number.** (log 4 - 1)/(8 pi^2) = 0.0049 is real and comes in, but it stands beside the free h M/mu, thirty powers of ten away. It decides nothing.

**What carries the row.** That one-loop stiffness of a flat direction pushes charge apart; for a potential that flattens it does the reverse.
