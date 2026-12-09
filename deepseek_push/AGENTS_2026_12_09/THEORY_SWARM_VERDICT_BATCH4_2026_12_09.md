# Batch 4 addendum (2026-12-09): G10c is a robust FAIL; the two-fluid kappa route is closed

Two lanes finished: G10C_BIAS and KAPPA_TWOFLUID. The parent re-ran G10C_BIAS's main script
(90 s, exit 0; every headline number reproduced) and the three KAPPA_TWOFLUID sympy scripts
(exit 0). This note adopts nothing and changes no gate word. Kappa = 1/2 and 5.41 remain FITTED.

## 1. G10C_BIAS: the inclination channel cannot move G10c; the offset survives at i >= 60 deg

The lane models the selection properly: `P(i_true | detected) ∝ sin i × S`, `S` either the mu0
(surface-brightness) selection or a face-on weight `(cos i)^beta`, intrinsic axes
`(1, 1-eps, q0)` with eps = 0.10-0.20 and q0 = 0.25-0.35, exact ellipsoid projection, `b/a`
inverted with `q0a = 0.20-0.40` and `sigma_ba = 0-0.25`, and the HI profile forward model
(including the turbulent floor). The one free parameter of each family is calibrated to the HUDs'
own axis-ratio fraction, `f(b/a > 0.7) = 0.343`; an isotropic thin disc predicts 0.336, so the
observed tilts are already isotropic.

- **Predicted 105-system median: -0.012 to +0.009 dex**, against the observed -0.647/-0.686.
- The mu0 term is **edge-on-biased** (an inclined disc is brighter), so it cannot produce the low,
  and it is incompatible with the observed b/a in 6 of 7 shape models.
- Intrinsic ellipticity suppresses the mean by <= 0.07 dex but leaves the **median at 0.000**: the
  effect lives in a low-inclination tail, and a median over 105 rows cannot be moved by a tail.
- Reaching the -0.10 line needs `beta = 1.5-3.7` (implying 39-74 % of `b/a > 0.7` against the
  observed 34 %); reaching -0.647 needs `beta = 13-31`.
- **AGC 114905 is not one of the 105**; at its measured tilt 31-32 deg it reads -0.727/-0.751.
  The 15-deg escape remains a fit, not a measurement.
- **Edge-on grade.** The 105's own `b/a < 0.5` fifth (n = 23, median i = 78 deg) reads
  **-0.664 [-0.833, -0.435]**. Resolved-HI rows at i >= 60: AGC 248945 (i = 66) -0.792, AGC 242019
  (i = 70.2) -0.458, AGC 191707 (i = 73.2) -0.645; average **-0.632/-0.667**. SPARC on the same
  chain reads **+0.017** (n = 87), gas-rich +0.017 (n = 31), faint quartile -0.068 (n = 17), so the
  method is clean at high inclination. The face-on third (b/a > 0.7) reads -0.425 — the *opposite*
  of the bias hypothesis.
- **Maximum justified shift: +0.030 dex** (95 % upper end of the most favourable justified corner),
  identical in dex on both footings: canonical -0.617, alt -0.656 — 5.5 %/5.1 % of the 0.547/0.586
  needed to reach -0.10.

**Word: G10c FAILS / FAILS. It is not an inclination systematic; the law is falsified on the
edge-on sample (n = 3 resolved, qualified by no primary distances; supported by the 105's edge-on
third and the absence of any tilt trend).** This **retracts SYNTH2's G10c forecast** (the 15->33 deg
bias landing at -0.001): the selection model says the required bias would overpredict round
galaxies (`f70` 0.43-0.54 vs 0.343) and needs `beta = 13-31`. SYNTH2's "one measurement from
NOT DECIDED" is not supported; G10c is a robust FAIL and the candidate's tally is 11/4/2, as the
parent's batch-3 correction already said.

## 2. KAPPA_TWOFLUID: the capstone's two-fluid crack does not deliver 1/2

- **Rank.** Two perfect dust streams with a relative velocity do give a rank-2 source map
  (`Pi_s = mu w^2`), but the anisotropic stress is bounded by
  `eps = Pi_s/(rho c^2) <= (v/c)^2 <= 1.1e-5` for every cold source. One complex field keeps one
  Noether current but has one amplitude, so rank 1 (a static complex field has `J^0 = 0`, no charge).
- **Rule 2 / 5.41.** One complex field = one conserved current, total 5.41 per baryon, but rank 1;
  two independent fluids = two conserved currents (rule 2 fails), and a two-component split is a
  new parameter.
- **Kappa.** The second channel's drive is `|grad(Phi-Psi)|/s = 2 eps Y`, so `mu'(0) = 1 + 2 eps`
  and `kappa = 1/(1+2 eps) = 1 - O(1e-5)`, not 1/2. The measured `kappa = 0.5000 +- 0.0015`
  (SPARC deep slope, PD10 B2) excludes it at ~333 sigma.
- `kappa = 1/2` needs `eps = 1/2` (w = 1/6; a positive radial two-stream has no static spherical
  equilibrium) and gives an O(1) slip: `|M_lens/M_dyn - 1| = 0.5`, 7692x the framework's own
  6.5e-5 bound at 310 kpc and `Delta chi^2 ~ 3.6e3` on the KiDS lensing-RAR rail (line 4).
- GW170817 (`c_T = c`) and `alpha_1` (no new vector sector) pass; they are not the killers. The
  exact failing constraint is the per-channel coefficient identity: both channels must enter with
  `cp = 1` in the vacuum's s-units; a cold second channel enters with `2 eps`.
- Even a successful count 2 would leave the clock-sector `u = 1 - 1/sqrt(2) = 0.2929` fitted.

**Word: FAILS. kappa = 1 - O(v^2/c^2), not 1/2. Kappa stays FITTED.**

## 3. State after batch 4

- **Kappa:** channel count (batch 1), non-channel structures (batch 3) and two-fluid (this batch)
  are all closed. The only coefficient-free number on record is 0.4607, not 1/2. FITTED.
- **G10c:** robust FAIL on both footings; the inclination rescue is dead. The law is falsified on
  the edge-on sample; this is now an empirical kill, not a theory debt.
- **Table:** form B 10/5/2; ceiling on the current words 11/4/2 (G0b fixed, G2 at the price of G6);
  12/3/2 only under P4R1's Pal 4 corner. No 17/0/0.
- The only live new-physics candidate remains SYNTH2's one-object cold sector, with K1 (CMB sound
  speed) and K2 (phase-key S' at the Sun) as its first kills; its kappa claim is withdrawn to
  FITTED and its G10c forecast is now retracted.
