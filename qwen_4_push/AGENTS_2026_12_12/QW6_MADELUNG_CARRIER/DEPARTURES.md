# QW6_MADELUNG_CARRIER · DEPARTURES (what was changed, relaxed or found wrong; nothing hidden)

Lane QW6_MADELUNG_CARRIER, qwen_4_push wave 2026-12-12. Criteria `FROZEN_CRITERIA.md` commit `912110c16f`
(committed alone, before any script, number or capture existed in this folder). Every item below is a departure from
the frozen text or a limitation of what was actually computed. None of them changes a gate word, and none is smoothed
away in the report.

## D1 · The lane brief's `R_core ∝ rho_c^(-1/4)` is not what `p = 3/2` gives

The brief states the Jeans core of the amplitude-weighted carrier scales as `R_core ∝ rho_c^(-1/4)`. The exact algebra
(T1d) gives `R_core = pi/mu_eff ∝ rho_c^(-p/3)`, so `p = 3/2` gives **`rho_c^(-1/2)`** for both `R_core` and
`lambda_J`. The `-1/4` exponent needs `p = 3/4`, i.e. `mu_eff^2 ∝ rho_c^(1/2)`, which is a `|psi|`-weighted kinetic
term, not the canonical `|psi|^2` (`|grad psi|^2`). **And `p = 3/4` PASSES BBN** (`R(3e8) = 1.288965e-5`), so the
`-1/4` core is not BBN-forbidden — it is simply not the Madelung weight. The lane does not adopt it and prints both
exponents. (An earlier draft of T1 asserted the `-1/4` branch was BBN-killed; the computed p-ladder refuted that and
the capture was corrected before the report.)

## D2 · The `T-3` twin's frozen check was refined after measuring

The criteria said the half-weighted twin "must fail the MW numbers (q_rho 0.6682 < 0.70, V_c 196.5)". Measured: the
**base N1 run also fails `q_rho`** (0.0932 / 0.0895), so `q_rho` does not discriminate the twin from the base. The
twin is therefore graded on the `V_c(R0)` band, which the base passes (214.4 / 219.4 in band) and the half-weighted
twin fails (196.5, 0.9 km/s outside the 5 km/s allowance below the LFL1 form-B floor 217.6). The refinement is
recorded here; the twin still fails on content.

## D3 · `C1` in the criteria was mis-stated and was re-frozen as a numerical stationarity check

The criteria said "`rho_* -> inf` in the N1 EL must reproduce the record's (N4) with `eta -> sqrt(2) eta`". That is
wrong twice: `rho_* -> inf` sends `mu_eff -> 0` (not to a constant), and the varying-`eta` substitution does not give a
factor 2 — it **degenerates** (T1b: the kinetic term becomes the total derivative `C_x/(2 kappa)` and the EL collapses to
`W'(p) = 0`). `C1` is therefore re-frozen as the check that the numerical solution of the constant-`eta` EL is a
stationary point of the record's functional `F` (finite-difference variation, `dF/deps -> 0` as `eps -> 0`), which is
the machinery check the control was for. The degeneration itself is the T1b result and is reported, not hidden.

## D4 · The `M1-N1` fixed point is not resolved at the N-a calibration (and the 2D iteration does not reach 1e-6)

At `N-a` (`rho_* = rho_c0`) the law gives `mu_eff/mu0 = 1161.3 (canonical) / 1254.4 (alt)` at the solar circle, i.e.
`lambda_eff = 0.0043 / 0.0040 kpc`, **9x below the vertical grid cell** (dz = 0.0373 kpc at z = 1.1). The 2D fixed-point
iteration does not reach the frozen 1e-6 tolerance (final relative change 2.92e-2 / 2.98e-2 after 40 iterations); the
1D spherical scheme does converge in the same regime (its `mu_ratio` and iteration diagnostics are returned by
`n1_spherical`; the solver's own tolerance is met). The 2D solution is therefore graded as the bracket it
is: `rho_c -> rho_ph` (the exact field), which is where the numbers `q_rho 0.0932`, `K_z 90.96` sit. **K7 is not
claimed**: the non-convergence is a property of the frozen Picard scheme and the grid, not a proof that no fixed point
exists. A Newton solve and a finer grid were not attempted (compute), and no word rests on K7.

## D5 · The `N-b` calibration has no converging Picard fixed point (positive feedback), and its SPARC row is not evaluated

`mu_eff^2 ∝ rho_c` is a positive feedback: where the carrier is dense the stiffness rises, which concentrates it
further. At the `N-b` calibration (`rho_* = rho_c(R_sun)`, `mu_eff ~ mu0` at the solar circle — the only regime where
the carrier matters) the 1D Picard iteration **diverges**: 80 iterations, `rho_c/rho_ph` drifts past 3.4x and is still
climbing (the 2D `N-b` run converged only because it is dominated by the grid's own smoothing). Only the two limits
converge: `mu_eff >> mu0` (`rho_c = rho_ph`) and the degenerate strict EL (`rho_c = rho_b`). The `N-b` SPARC row is
therefore **NOT EVALUABLE** and is not quoted as a number; the divergence itself is reported as a property of the law.

## D6 · The SPARC absolute line 0.0660 belongs to a statistic this lane does not reproduce

The record's SPARC grade (`0.0563` canonical / `0.0558` alt against `0.0660` / `0.0658`) is a QX8 per-galaxy fit
statistic (free `Upsilon`, distance, inclination per galaxy). This lane's frozen grader (fixed `Upsilon_disk` in
`[0.20,1.20]` fitted per galaxy, `Upsilon_bulge = 0.70`, all rows, rms of `log10(g_obs/g_law)`) gives 0.1160 / 0.1183
on the same data — a different quantity, not comparable to the line. The lane therefore grades the **N1 shift** of its
own grader, which transfers to any statistic, against the law's own margin to the record's line (`0.0097` / `0.0100`
dex). The report does not claim a pass of the absolute line on its own numbers.

## D7 · The HUD retention model is a frozen modelling step, not a derivation

`f_ret = 1 - exp(-(r_t/R_core)^2)`, `g_pred = g_b + f_ret (g_law - g_b)`, `r_t = 3.217 kpc` (= `rt_meas 4.501715166606062`
x `ratio 0.7145579629533432`), `g_b = Vc_central^2/r_t`, `rho_c = rho_ph(r_t)` from the law's point-mass phantom. The
record has no Jeans-retention model; this one is the minimal monotone form with the derived `R_core = pi/mu_eff`. It
uses `Vc_central` as the baryon proxy and the J-corner radius as the object's radius; both are the record's own numbers
but the *retention* law is the lane's. No HUD word is carried beyond "the record's residuals shifted by this model".

## D8 · `AGC 114905` has no graded HUD residual in the record

It sits in the FRD1 ten-object table (`graded = False`), excluded from the 105-row HCR1 join (`join/results.json`
`excluded`). It is printed as its own row with its own `R50 = 7.5 kpc` and `Vflat_law = 76.93 / 80.39 km/s`, and is not
merged into the HUD statistic (which is the record's own rule).

## D9 · The HUD "upper endpoint" is the 97.5th percentile of the bootstrapped MEDIAN

The record's `-0.2849 / -0.3229` are the upper ends of the 95 % CI of the *median* under a 4000-draw bootstrap with
per-object noise (seed 11), not the per-object 97.5th percentile (which is +0.312 / +0.275 on the raw rows). The lane
rebuilt the per-object sigma from the Leisman `W50`, `e_W50` by object name and **reproduced the record's CI exactly**
(`[-0.501681, -0.284864]` / `[-0.540073, -0.322896]`, control C5) before shifting the residuals. The shift is evaluated
on the same statistic.

## D10 · The one-`rho_*` requirement is quantified, and it is the twin `T-4`

The MW's own solar circle demands `mu_eff/mu0` in `[0.3, ~0.75]` for `q_rho >= 0.70` and `>= ~10` for `V_c(R0)` in the
LFL1 band (the ladder, T3); the HUD's `+0.15` dex target demands `rho_* = 1.7143e-23 kg/m^3`, i.e.
`mu_eff/mu0 = 4.85` at the MW, which gives `K_z(R0,1.1) = 82.03` (7.10 errors). The intervals are disjoint; the twin
`T-4` (a per-sector `rho_*`) is rejected on that content.

## D11 · Units: the 2D grid works in PSR1's (kpc, Msun, km/s) units

`axi2d_common` densities are `Msun/kpc^3`; `rho_c0 = 33.4866 Msun/kpc^3 = 2.271698e-27 kg/m^3`. An early draft of the
T3 script divided a code-unit density by the SI `rho_c0` and produced a nonsense `mu_eff/mu0 = 1.57e17`; the run was
killed, the conversion was made explicit (`RHO_C0_CODE`, printed beside PSR1's own `RHO_CRIT x Omega_c = 33.8574`), and
no number in this lane's report comes from the defective run. The T1/T2/T4 scripts are SI throughout and the cross-check
is printed in T3.

## D12 · The record's `F[C,Q]` is not solved in 2D with N1

The record defines `F[C,Q]` only in 1D spherical symmetry, and T1b proves it does not admit the N1 weighting (the
kinetic term degenerates). The 2D `M1-N1` model is N3's linearised low-pass with N1's stiffness — a reading, exactly as
N3's own M1 was in `QW6_G16_AXI2D`. The lane's T3 numbers are therefore T3-of-a-reading, and every word carries
"the record's F[C,Q] is not solved".

## D13 · Twin labelling and the K-names

The T3 capture's internal gate keys are named `K3_kill_q_rho` and `K2_kill_vc` to match the criteria' kill list
(`K1` = `|p| >= 1`, `K2` = G12 regression, `K3` = `q_rho < 0.70`, `K7` = no fixed point, `K8` = ghost). The K1 row is
evaluated only for the `N-b` calibration (where the strict reading is defined); under `N-a` the literal N1 EL
degenerates (`p = 0`, no dark mass), so K1 cannot fire there for a different reason, printed in T3.

## D14 · Two control tolerances were set after measuring, not before

**C1** (the stationarity check) was frozen as "`dF/deps -> 0`" with no number. The finite-difference derivative bottoms
out at the `trapz` quadrature floor: `|dF/deps|/F = 7.6e-9, 1.7e-8, 2.0e-8` at `eps = 1e-3, 5e-4, 2.5e-4` — i.e. zero to
`<= 1e-5` relative, not monotone in `eps` at that floor. The control grades `<= 1e-5` relative and says so. **C4** was
frozen as "60 galaxies, < 5e-3"; a 60-galaxy subset median differs from the 175-galaxy one by 0.0124, so the control now
runs **all 175** galaxies with a 2e-3 tolerance (it passes at the printed precision). Neither relaxation touches a
gate number; both are printed in `twins/controls/controls.out`.

## D15 · The twins' runner requires the marker, and the JSON carries the termination line

Three of the four twins initially exited 1 by *crashing* (a wrong `LANE` depth in the generated `case.py`), which a
nonzero-exit-only check would have scored as "caught". The runner now requires **both** a nonzero exit and the printed
marker `FAILS AS REQUIRED`; all four twins then failed for their own reasons (T-1 `R(3e8) = 6.697661e7`; T-2
`d ln mu^2/d ln rho_c = 0.666667`; T-3 `V_c(R0) = 196.5` outside the band; T-4 the disjoint `rho_*` intervals). The
results JSON's `termination` key was stamped by a post-run one-liner after the four scripts' JSON writes; no number
changed (the key is a string).

## D16 · The independent verification's findings, and what was fixed

A second agent verified this lane in the same folder (`VERIFY_INDEPENDENT.md`, commits `2f51e6e42a` / `75266ed35f`,
scripts under `verify/`; additive, not this lane's report). It reproduced T1 (the Madelung split, the degeneration,
the `R_core` exponent, the OSP2 intervals), T2 (`R(3e8) = 2.480615013209e-18`, `Delta N_eff = 1.85e-17`), T3 `N-a` to
the printed digits (`q_rho 0.0932 / 0.0895`, `K_z 90.96 / 95.32`, `V_c 214.4 / 219.4`; its damped Picard converges,
14 iterations), the T4 HUD `N-a` shift (`0.0000`), and the controls/twins final state (21/21, 4/4). It found four
defects in this lane's artifacts, all accepted:

1. **`N-b` does not converge.** Its damped outer run oscillates (`5.62e7 -> 1.95e4 -> 3.48e7 -> 2.61e5`), so this lane's
   "settles after 6 outer steps" was a **loop-exit, not a convergence**. Corrected in the report: the `N-b` table is a
   6-step snapshot of an oscillating map and no word rests on it. It also gives a different 3-step snapshot
   (`q_rho 0.9138`, `V_c 178.1`) — the spread between snapshots is the point: there is no fixed point to quote.
2. **`AGC 114905` was parameterised with `Vflat_law` (76.93 / 80.39 km/s)**, which is the *law's predicted flat
   velocity*, not a measured circular speed. The AGC retention row is **withdrawn**; the correct statement is the
   record's own: AGC 114905 is ungraded in the 105-row HCR1 join.
3. **The T2 "BBN-only constraint" quoted the `z = 3e8` row (5.41e15) instead of the binding `z = 0` row.** Corrected:
   the binding bound is `rho_*/rho_c0 <= 1.8039e7`; the `z = 3e8` row alone would allow 5.4117e15. The T2 capture now
   prints both and names the binding one.
4. **The SPARC line.** Its binned-RAR statistic (30 log bins, `>= 5` points, median) gives `rms = 0.0560`, *inside* the
   0.0660 line; this lane's per-galaxy free-`Upsilon` grader gives 0.0713 and is not that statistic (D6 stands). Both
   are printed; the lane grades the N1 shift, not the absolute.

Its verdict is unchanged from this lane's: **NO-GO**, `K1` / `K3` on `q_rho`. Nothing in the verification moves a gate
word or adopts N1.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.