# CONE1N: verification of the CONE1 result and the note written from it

**Status.** Post-run verification of lane `CONE1_subluminal_khronon_window` (word `CONE1-SUBLUMINAL-HEALTHY-WINDOW`, 8/8 on
both footings). Not pre-registered. Information only: no gate word moves, nothing is adopted. Frozen v3s, kappa = 1/2
FITTED. The canonical and alt footings are computed separately and never pooled.

**Bottom line.** The lane's result reproduces: the same spectrum, window and numbers come out of the lane's own script
re-run on a random sample, out of a rebuilt Lean certificate, and out of a separate derivation with different code and a
different gauge. One exact formula is new (the scalar front speed on a background, with its angle dependence). The result is
a statement about linear health and causal cones. By the programme's own follow-up lane CHER1 the subluminal window is
excluded by cosmic-ray Cherenkov losses unless the new sector decouples from matter near the TeV scale; this note says so on
its first page.

## What was checked, in the order it was done

| | check | result |
|---|---|---|
| V1 | 240 of the lane's 3838 grid points (110 canonical, 130 alt; `random.seed(20261219)`) removed from a scratch copy of the lane and recomputed by the lane's unedited script, with C5's unedited machinery | 240 of 240 identical: mode, zero-root, unstable and ghost counts at all 11 wavenumbers; front speeds equal to the last digit (largest relative difference 0.0). The script then re-evaluated 8/8, exit 0 |
| V1 | the three registered mutations, re-run in full on their 88-point grid | exit 1, 1, 1, each with its registered bite (M1 C3, M2 C5, M3 C4); outputs equal the committed ones apart from the timing line |
| V2 | `SubluminalWindow.lean` and its false twin rebuilt in the pinned Lean project | exit 0 with 4 theorems on `propext`, `Classical.choice`, `Quot.sound`; twin exit 1 with 3 errors; both logs byte-identical to the lane's committed `compile.txt` and `compile_MUTATE.txt` |
| V3 | independent derivation of the quadratic action (`cone1n_independent_modes.py`) | 12 of 12, exit 0; false twin (eta -> -eta in the P kinetic term) 8 of 12, exit 1 |
| V4 | prior work, read at the sources by AI agents | see the note, Section 1; the search was not exhaustive |

## V3 in detail

The script expands the action with its own sympy code in its own gauge (h_xz = h_yz = h_zz = 0 for a wave along z; ten
fields: lapse, three shift components, three metric components, three components of P). It does not import, read or execute
`c5_health.py` or `cone1_window.py`. It reads one file of the lane, `cone1_results.json`, for the number comparison in I12.

| id | what it establishes | how |
|---|---|---|
| I1 | tensor, two transverse and scalar sectors decouple | from the derived matrix |
| I2 | tensor: omega^2 = k^2, two modes | from the derived matrix |
| I3 | transverse P: omega^2 = (K + gamma k^2)/eta, one mode per polarisation | from the derived matrix |
| I4 | scalar: omega^2 = gamma k^4/(K(2+3 beta)/beta + eta k^2), one mode | from the derived matrix |
| I5 | five propagating modes | degree of the determinant in omega^2 |
| I6 | kinetic coefficients positive: tensor 1/(4K), transverse eta, reduced scalar equal to the stated form | from the derived matrix, constraints solved |
| I7 | front speeds squared {1, gamma/eta, gamma/eta} | algebra on the formulas of I2 to I4 |
| I8 | scalar group velocity squared over front speed squared peaks at 32/27 | algebra on the formula of I4 |
| I9 | principal symbol on a constant background, exact in u0 | 10 x 10 determinant of the derived matrix (most of the run time) |
| I10 | zero of the scalar front speed along the field at beta = 2 eta u0^2/K; largest value across the field | algebra on the formula of I9 |
| I11 | no static entry outside the shift-shift block depends on beta or eta | from the derived matrix at omega = 0 |
| I12 | a0 L*, eta_min/gamma - 1 and beta_min on each footing | recomputed in SI; largest relative difference from the lane 3.9e-7 (the lane prints 8 digits) |

Honest limits of V3:

- It is independent in code and gauge. It is not blind: the script was given the lane's formulas to compare with.
- I7, I8 and I10 are consequences of formulas the other checks confirm. The false twin cannot move them and does not. The
  twin fails I3, I4, I6 and I9. The front speeds are tested against the derived matrix by I9.
- The derivation was first made by a separate AI agent in a scratch area, barred from the lane's code, and then consolidated
  into this script. The script was committed before its first run in the repository. A later commit removed wall-clock times
  from its output files so that a re-run reproduces them byte for byte; the committed outputs come from that version, and no
  check, formula or threshold changed between the two.

## What the checks added to the lane

1. **The exact scalar front speed on a background.** The leading power of k in the determinant is
   (v^2 - 1)^2 (eta v^2 - gamma)^2 [eta v^2 - gamma(1 + 4 eta u0^2 sin^2(theta0)/K) + 2 eta gamma u0^2 cos^2(theta0)/(beta K)],
   so v_s^2 = (gamma/eta)[1 + (4 eta u0^2/K) sin^2(theta0) - (2 eta u0^2/(beta K)) cos^2(theta0)]. The lane had the maximum
   over direction and, numerically, the boundary. One formula gives both.
2. **A correction of wording, with no check changed.** The lane's numerical C1 compared every scalar front speed with the
   maximum over direction. The exact speed depends on direction. At the candidate the difference is at most about 1e-15,
   far below the lane's 1e-9 tolerance.
3. **A group-velocity condition.** Every group velocity is at most c only if eta >= (32/27) gamma_L. The candidate
   (eta = 1.25 gamma_L) meets it; the part of the window with gamma_L <= eta < 1.185 gamma_L does not.

## What limits the result (from the red-team pass; all are in the note, Section 6)

1. Gravitational Cherenkov radiation: lane CHER1's post-run estimate excludes the subluminal window by about ten orders of
   magnitude unless the coupling of the new sector to matter is cut off below about 0.3 to 110 TeV, depending on path length,
   cosmic-ray energy and footing. CHER1 is the programme's own lane and was not re-derived here.
2. The lapse and shift obey elliptic equations. The lane's C8 was checked only as cone inclusion of the five wave modes;
   whether a test body sees an instantaneous response was not computed.
3. A degenerate infrared: at zero field the effective coefficient of the acceleration-squared term is 2, where the
   khronometric scalar speed is zero. The gamma k^4 term carries the dynamics. C5's weak-coupling estimate was not re-verified.
4. Near the boundary beta -> 2 eta u0^2/K the scalar is arbitrarily slow along the field.
5. Frozen coefficients: a constant background on flat space is not an exact solution, and background gradients are dropped.
   The longest wavelengths of the grid do not test galactic-scale perturbations of a galaxy.
6. Not examined: matter coupling in the mode analysis, preferred-frame and BBN bounds on beta (lane PFT1), non-linear
   stability, cosmology beyond de Sitter, the beta < -2/3 branch.
7. An effective theory. LVUV1's mapping onto Horava variables is information, not a UV completion.

## Not re-verified

The other 3598 grid points; C5's de Sitter closed form and strong-coupling estimate; lanes CHER1, LVUV1 and CUT1; the
references' full texts beyond the passages the note relies on.

## Files

| file | what it is |
|---|---|
| `CONE1_subluminal_window_2026.tex`, `.pdf`, `CONE1_tex_build.txt` | the note (7 pages) and its build log |
| `cone1n_independent_modes.py`, `.out`, `.json`, `_MUTATE.out`, `_MUTATE.json` | V3 and its false twin |
| `rerun_compare.py`, `rerun_compare.out`, `rerun_recomputed_240.jsonl` | V1 comparison and the 240 recomputed grid lines |
| `rerun_normal.out`, `rerun_M1.out`, `rerun_M2.out`, `rerun_M3.out`, `rerun_exit_codes.txt` | logs of the lane's script re-run in the scratch copy |
| `lean_rebuild.out`, `lean_rebuild_MUTATE.out` | V2 |
| `CONE1N.zenodo.json`, `CONE1N_publish.py` | deposit metadata and the gated kit (`--prepare` contacts nothing) |

To reproduce, from this folder: `python3 -I -B cone1n_independent_modes.py` (exit 0), the same with `--mutate` (exit 1),
and `python3 -I -B rerun_compare.py` (exit 0).
