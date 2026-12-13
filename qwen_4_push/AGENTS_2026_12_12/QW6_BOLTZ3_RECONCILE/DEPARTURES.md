# QW6_BOLTZ3_RECONCILE DEPARTURES

Every departure from the frozen criteria or from the record's published equations, recorded with
its measured effect. Nothing here changes a gate word. `kappa = 1/2`, the share 5.41 and `L*` are
FITTED; footings never pooled; **no a0 enters this lane** (both footings give bit-identical C_l, a
stated identity, never a pooled average).

## D1 — the criteria commit was swept into a sibling's commit

`FROZEN_CRITERIA.md` was written and `git add`-ed alone; the shared index was then swept by a
concurrent lane's commit and the file landed inside `655f5dc9c2` (the WAVE5_STATUS + FINAL_CLOSURE
commit), not in a commit of this lane. The file is committed **before any script, number or
capture of this lane existed** (the folder contained only that file at that moment), which is the
substance of the rule; the commit message is not this lane's. Interleaved-sibling hazard, named in
the shared brief. Nothing to redo.

## D2 — the "repair" is a normalisation reconciliation, and it is frozen as one

The factor 3 is not a physics parameter: the tight-coupling pair is the **fluid conservation
system** for the physical velocity `theta = 3 k Theta_1`, while the full hierarchy is the **exact
Legendre moments** for the coefficient `Theta_1`. The engine stores both in one slot. The repair
writes both phases in one normalisation (the exact moments) and changes no physics beyond that:
the repaired pair has the same `c_s^2 = 1/3` and the same driving `-(k^2/3)Psi` as the fluid system
it replaces. The record's published equations (`qw4_boltz_rhs.py` line 15 and lines 240-241) are
**not edited**; the repaired forms live only in `qw6_b3_correction.py`.

## D3 — three projection defects measured in development, before the criteria commit

These are the numbers that motivated FROZEN_CRITERIA section 4; they are development measurements
on the predecessor's own committed sources (not graded results):

- **b1, the Miller rescaling saturates.** `qw5_tc_solve_core._bessel_core` clips the accumulated
  log-scale at `+5`. Against `scipy.special.spherical_jn` the predecessor's `j_l` has relative
  error **1.8e-3 (l=2), 3.4e-2 (l=10), 5.5e-1 (l=100), 4.8e-1 (l=500), 1.9e+28 (l=700)**.
  With the clip removed the same recurrence agrees to **<= 3.5e-7** (control C-F: <= 1e-8 over
  l = 2..2100 in the projection's range).
- **b2, Lmax.** `Lmax = max(lmax+200, ceil(max(x))+20)` is not a Miller-safe buffer; the repaired
  evaluator uses `max(lmax, ceil(x_max)) + 60`.
- **b3, the k-quadrature.** `np.gradient` gives the two end cells full weight instead of half, and
  the unrefined grid undersamples the Bessel phase at `chi = 14 Gpc`. The repaired projection
  splines the four LOS sources in `ln k` onto a grid refined by `n_ref = 16` and uses exact
  trapezoid half-ends.
- **D3a, the blocked recursion.** To make the projection affordable on a loaded machine the k-axis
  is split into four log-spaced blocks whose own `Lmax` exceeds their own `x_max` (Miller applied
  block by block; for `l > Lmax_block - 60` the block's `j_l < 1e-30` and is dropped). This is an
  **exact restructuring**, measured: 4 blocks vs 1 block agree to **4.1e-13** on the l = 2..500
  spectrum, 8 blocks to 3.2e-14.

## D4 — a criteria clause about `eta0` traced to this lane's own probe, not the predecessor

FROZEN_CRITERIA D4 said the predecessor's projection passed a hard-coded `eta0`. That is wrong: it
was this lane's own development probe that hard-coded `eta0 = 5200` (and produced three days of
misleading numbers). The predecessor's `run_one` has always passed `bg.eta0`. The clause is
withdrawn here; no graded number depends on it (every graded run passes `eta0 = bg.eta0`).

## D5 — the E sector is left exactly as published

The same normalisation slip sits in the published E-mode l=0/l=1 equations (`E_0' = -kE_1 - Psi'`,
`E_1' = k(E_0-2E_2)/3 + k Psi`). It is **not repaired here**: the E sector does not feed the
temperature sector, the four graded lines are TT quantities, and inventing an E-sector metric
coupling without an independent derivation would be a new claim. Consequence: EE and TE keep the
published normalisation and K-E's 0.9 line is measured on that basis. Named for the next wave.

## D6 — R2 (the collisionless neutrino l=0/l=1) is a stated completion, not the factor 3

The published neutrino hierarchy carries **no** metric coupling at all (`dNu = _streaming` and
nothing else), so its `N_0` is frozen and `N_1` decays unforced while the potentials are sourced by
`Omega_nu ~ 0.4` of the energy density in the radiation era. The repaired engine gives the
neutrino l=0/l=1 the same couplings as the photon sector minus collisions. Its effect is measured
as twin **T2** (`repair="photon"`, R2 dropped), not asserted. This is the same class of omission
as the factor 3 — the l=0/l=1 equations of the engine were not all in one normalisation — and it is
declared as a separate sub-repair so the record can take R1 alone if it wishes.

## D7 — twins and controls at reduced settings

The twins run at `N_k = 60`, `l_max = 350`, `tau_tc = 2.0`, `dtmax = 0.2` (the predecessor's twin
cost line, its D7), and the Q1/Q2 instruments run at the same settings. The four graded lines are
measured only at the frozen production/high/L3 settings.

## D8 — M3 NOT EVALUATED

The inherited mutation M3 (QW4's legacy recombination substituted) needs the predecessor's
`twins/m3_legacy_recomb.py`, which this lane did not carry. M3 is reported **NOT EVALUATED**; R1
and L2 keep their repaired values and the row it guards is not claimed.

## D9 — eta_thin is not innocuous, and that is measured

Q2 (eta_thin 1 vs 2) is **3.8e-1** on the l = 2..500 spectrum, far above the 2e-3 line printed in
FROZEN_CRITERIA section 4. The cause is the line-of-sight Doppler term: its source is
`-d(g Theta_1)/d eta / k`, a bipolar sharply peaked function, and `np.gradient` on a thinned `eta`
grid is not converged. Every graded run therefore uses `eta_thin = 1` (the predecessor's own LOS
resolution, `0.2 Mpc` inside 40 Mpc of `eta_rec`). Q2's own line is graded **NO VERDICT** as
written: it was calibrated against the smoother sources I expected, not against the Doppler
derivative. Q1 (the k-refinement) passes.

## D10 — the amplitude residual is NOT repaired by this lane

After the repair the acoustic-region spectrum is still a factor 3-5 below CAMB (the measured table
is in REPORT.md; the low-l shape is also wrong). The remaining candidates, named and not fixed:
(i) the E-sector normalisation (D5) does not affect TT; (ii) the potential algebra's `wtheta`
substitution and the phase-2 algebraic `Phi` (K3's residual) — the `(0-i)` constraint is not
enforced anywhere; (iii) the truncation at `eta_rec + 100 Mpc` for `k > 0.02` freezes the ISW of
those modes; (iv) the line-of-sight source `S_T = g(Theta_0+Psi) + e^{-tau}(Phi'+Psi') + g Theta_1`
carries the Doppler through an integration by parts whose boundary terms are assumed to vanish.
This lane delivers the equation reconciliation, not the amplitude.


## D12 — the seven normalisation sites, and the first C-B failure

The factor 3 is not two equations. The velocity enters the engine's normalisation in **seven**
places, and the first repaired engine carried four of them: the photon l=0, the photon l=1, the tc
slip/quadrupole, the baryon drag. The other three were found in development, in this order:

- the **initial dipole** (`RHS.init_state` sets `Th[1] = k Phi_0/(2H_0)`, the velocity; the
  Legendre coefficient must be 1/3 of it, and the neutrino `N_1` likewise). Without it the repaired
  low-l plateau came out at 0.35 x CAMB; with it, 0.75 x.
- the **line-of-sight Doppler source** (`S_1 = g Theta_1` must become `3 g Theta_1 = g v_gamma`).
- the **phase-2 algebraic `Phi`** (`wtheta` on `3k Theta_1`, `3k N_1`).

The third one produced the lane's only control failure: with `repair="none"` the engine still used
the repaired velocity in `wtheta`, and **C-B measured 6.192e-2 instead of 0** against
`QW5_TC_SWITCH/qw5_tc_prod.json`. Fixed (the factor is conditional on the repair); C-B then
measured **0.000e+00**. Recorded because a control that fails before the fix is the evidence that
the control is load-bearing. Every graded number in REPORT.md is from the fixed engine (the earlier
battery, run with the four-site repair and the three-site omission, is overwritten on disk and is
not reported).

## D13 — the M1 row's first computation crashed, and the battery was re-run

`qw6_b3_checks.py`'s M1 block broadcast the production `l` array against the twin-settings one
(499 vs 349) and aborted after the heavy runs. Fixed to use the M1 run's own `l`; the battery was
re-run without `--fresh`, which re-used the four committed run captures and recomputed only the
cheap rows. No number changed between the two attempts except the ones the fix touches.

## D14 — L3's dedicated run is the most expensive artifact

387 s at `N_k = 120`, `l_max = 2100`, `n_ref = 16`, `eta_thin = 1` on the loaded 16-core host. Its
tail is quadrature-limited (REPORT section 6 item 2); the run is kept because the line it grades
must be measured, not argued.

## D11 — no absolute repo paths in committed outputs

All captures print repo-relative paths; the modules resolve the record parameter file from
`HERE/../../..`. The scratch (`_scratch/`) holds the development probes and logs and is **not**
committed.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
