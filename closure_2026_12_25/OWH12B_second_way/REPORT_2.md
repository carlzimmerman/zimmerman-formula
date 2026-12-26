Information only; adopts nothing; kappa = 1/2 and 5.41 FITTED; footings never pooled.
# OWH12B, second task: a helper vector inside K_ij in place of lam theta^2
Change: k_ij = K_ij - h_ij D_m L^m / N in gravity's part, no lam. The equations were written out anew (`t10_equations.py`); they give the old ones back entry by entry without the helper, and agree with the moved action at full size to 3e-10 (`t10a`). By hand: varying L gives D_m k = 0, so k is even on each slice; only div L enters, its other two parts appear nowhere.

**R1. Motions beyond 2 gravity waves + 3 per dust, form A** (exact fractions, `t10b`): 0 along, between and across the flux; 0 in the wall (all three); 0 below the wall; 0 for two kinds. This count does not lean on the background held by hand: the top coefficient stays 2.000 times that of a lam = 1 clock as all numbers shrink from 1e-2 to 1e-6 (without lam and helper it sinks away to 5e-13).

**R2. Form A, w^2/(4 pi G rho_total)** (`t10c`): the same as with lam = 0.001, to all 11 digits shown. Another choice of coordinates moves the 8th digit.
| patch | with the helper |
|---|---|
| i | -0.4733459, +0.5895051 |
| ii | -0.3034111, +3.2605061 |
| iii (wall) | -0.7439121, -7.7804564 |
| two kinds | -2.5022428, -0.4014931, +0.7682649 |

The slices' own expansion in these motions (ripple of height one) is 3.8e-16 of the rate on patch i; with lam = 0.001 it was 2.6e-13. No 1/lam is left.

**R3. Streaming calm charge (3/5 c), extra motions** (`t10b`)
| form, state | helper | lam 0.001, no helper | multiplier Z^m D_m theta |
|---|---|---|---|
| A, momentum not balanced | 0 | 1/2 | 1/2 |
| A, balanced | 0 | 0 | 0 |
| B, not balanced | 1/2 | 1 | 1 |
| B, balanced | 0 | 1 | 1 |

The plain multiplier cures nothing: it acts like lam to infinity (form B's extra motion is still there, w^2/k^2 = 4.2e15 on patch i).

**R4. Lumpy moving box** (`t10e`): yes, the bracket of the lapse equations is still there (48 of 49 waves, largest 4.7 in the box's units; 2e-15 with the push off, which checks the whole bracket). But it need not vanish now: the helper answers it. Energy condition (49 waves) and helper condition (48) together: 97 conditions, exactly ONE zero direction. That one is the overall rate of time (N to c N): a lapse positive everywhere (0.34 to 2.00 of its mean) with its helper. All else is fixed once. So 2 conditions per place, no half motion.
How far from singular: next smallest over largest singular value 0.20; with each wave measured in its own k, 0.089 (smallest 1.24, where empty space has 1). No even flux: 0.197 (smallest 1.16); expanding: 0.077 (1.19); push 5 times too strong: 0.027 (1.50). At the real sizes of patches i and iii: 1.000. Reason: the helper condition commutes with itself, so the bracket drops out of the determinant, which is the square of one elliptic operator, -lap + k_ij k^ij + 4 pi G (E + S).

**R5. Even universe** (`t10d`): 3 H^2 = 8 pi G rho, no factor (with lam: 3 H^2 (1 + 3 lam/2) = 8 pi G rho). The helper equation is empty there. An even div L would change H; on closed slices it is zero by itself. On endless slices the equations with matter force it to zero; by hand, with vacuum energy alone it stays free, so a rule "no even part" should be written into the action.

**R6. Form B with the helper**: 0 extra motions (along, between, across, wall, two kinds); the fast motion is gone. With momentum held unbalanced by hand a half motion shows, of size (momentum) x (push squared); by hand it should be absent in a true state (four conditions per place). I did not run form B in the box.

**Ill, asked or not**
1. The helper touches no motion of matter: calm charge in the wall still falls together at every wavelength (-7.78 on iii).
2. Form B keeps its other faults: below D0/2 the flux is not fixed (determinant zero), and the angle in the upper wall where its flux equation has no answer is not touched.
3. The set turns singular only where the elliptic operator above loses its sign. With dust and vacuum energy it is positive; the push's own part counts only near lengths c^2/a0. Not proved for every state.
4. Lapse and helper follow at once from the whole slice (no delay), as chi and y do; they need a rule far away.

**Not done**: a solved ripple on lumpy moving matter; slices through a black hole; form B in the box; anything on data. In the box space is flat by hand and the wall is left out of W. **Blindness**: no OWH13 folder, OWH12 folder, git log or notes were opened. I knew from the coordinator that the first task's numbers agreed.
