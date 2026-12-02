# ARA3 family A — FROZEN CRITERIA: an isotropic external-field response

> **The Gaia DR4 wide-binary fit carried NO registered label when this file was written.** Registered primary fit of
> 2026-12-02: gamma-hat 1.1375 +- 0.0475 (canonical), 1.1575 +- 0.0487 (alt), 7,416 pairs at 2-30 kAU, statistical
> error only; contamination by unseen companions can only raise the ratio. Nothing here scores that fit as a pass or a
> fail; distances to it are printed in units of its error and are never called support. kappa = 1/2 FITTED; footings
> never pooled; rule 6 stays ADOPTED; form B stays the form the record closes on; this lane adopts nothing.

Parent: `closure_2026_12_03/ARA3_action_search_all_gates/FROZEN_CRITERIA.md` (3b1e61673c), family **A**. Gate names are
the parent's G0-G15, each mapped to ARA2's row names (`ARA2_bare_law_relativistic_action/FROZEN_CRITERIA.md`) with
ARA2's bounds. Committed ALONE, before any derivation or number of this lane. A change after this commit is a dated
entry in `DEPARTURES.md` here, with its reason.

## 1. The model class (defined before anything is computed)

Kernel everywhere: nu(y) = 1/(1 - exp(-sqrt y)) (Arm A), AQUAL form mu by x mu(x) = y. a0 = 9.36e-11 (canonical) and
1.13e-10 (alt) m/s^2 as the frozen pipeline rounds them (9.3603e-11 / 1.1312e-10 where SI precision matters).
External fields: prereg primary g_e = 1.778e-10 m/s^2 (observed); 2.078e-10 and 2.32e-10 printed beside, as ARA2.
Newtonian external argument y_eN by the closure inversion y nu(y) = g_e/a0 (Amendment 10's A1: 1.28903 canonical,
0.99240 alt).

- **A-i (rms-sum, by hand).** Internal relative acceleration g = nu( sqrt(y_i^2 + y_eN^2) ) g_N,int, the external field
  acting uniformly on every body. Two compositions are named, per-body and total-mass.
- **A-ii (scalar-rescaled a0).** a0_eff = a0 f(g_e/a0), constant across a bound system; internal law nu(g_N,int/a0_eff).
  f is a free function; f(0) = 1 keeps isolated galaxies. Printed as gamma_v against f, and the f the band would need.
- **A-iii (split field, with a Lagrangian).** The Newtonian field is split by a linear, isotropic, translation-invariant
  smoothing operator S of length ell: g_s = S g_N (environment), g_r = (1 - S) g_N (local). QUMOND form A-iii-Q:
  Lagrangian L = rho Phi - (1/8 pi G)[ 2 grad Phi . grad Phi_N - a0^2 Q(Y) ], Y = (|g_r|^2 + |g_s|^2)/a0^2, Q'(Y) = nu(sqrt Y);
  AQUAL form A-iii-A with the same Y built from the full potential. S is made local by an auxiliary field psi with
  (1 - ell^2 grad^2)^n psi = Phi_N (n = 1 Yukawa kernel, n = 2 the cusp-free kernel). ell is a free length, scanned.
- Anything better found is added as A-iv with its definition before it is computed (logged in DEPARTURES.md).

## 2. Gates (parent order; a family dies at its first FAILS; NOT EVALUATED is not a pass)

| gate | ARA2 row | PASSES iff |
|---|---|---|
| G0 | — | one covariant, local action written; its static weak-field limit derived (sympy and/or a discrete variational identity check), not assumed |
| G1 | S3 | \|Q2\| <= 5.2e-27 s^-2 (Park 2026, 2 sigma) on both footings at g_e = 1.778e-10 for the family's own field equations, with an independent second calculation; Hees 2014 (9.0e-27) printed beside. "Q2 = 0 by symmetry" counts only with the symmetry argument written for the actual field equations and the residual (finite ell) computed |
| G2 | W (prediction) | gamma_v through the frozen estimator (`prep_2026/gaia_dr4_prep/wide_binary_pipeline.py` model_medians + fit_gamma, untouched) with Amendment 10's own PART D population, debias control and composition grades (total-mass = floor grade; benchmark-corrected = top grade, f_tm recomputed for the family's kernel by Amendment 10's exact two-body quadrature) inside Arm A's band: canonical 1.1614-1.1814, alt 1.1917-1.2267. Base seed plus a 6-seed battery; the battery centre is the reported number. Distance to tonight's fit printed in units of its error, no verdict word |
| G3 | S1, S2 | PPN gamma, beta as ARA2 (2.3e-5, 1e-4 at 1 AU); static anomalous radial acceleration < 1.4e-15 m/s^2 at Mars and < 7.0e-15 at Saturn on both footings (`prep_2026/planetary_doors/BOUNDS.md`), including every finite-ell term |
| G4 | G | c_T = c derived for the action (GW170817 window) |
| G5 | L1 | Phi = Psi derived |
| G6 | — | the record's outer-globular-cluster row recomputed for the law, else NOT EVALUATED |
| G7 | (e) | no particle species, no dust term |
| G8 | H1, H2, H3 | as ARA2 |
| G9 | S4 | alpha1, alpha2 computed for the action, else NOT EVALUATED |
| G10 | R | isolated galaxies: the static law reduces to the registered nu (shown, with the size of finite-ell corrections); a record grader score only if one exists for this law, else the reduction is printed and the cell reads NOT EVALUATED for data |
| G10b | — | dwarfs in an external field (Crater II, Fornax-type) and the Chae et al. external-field detections: does the evidence REQUIRE the anisotropic AQUAL response or only its strength? Quoted from sources read, look-ups marked PROVISIONAL; NOT EVALUATED unless computed against data |
| G11-G14 | L2, M, C, B | as ARA2's rows; a row transferred from ARA2 only if the family's static law equals Arm A's in that regime (shown) |
| G15 | W (label) | NOT EVALUATED until the registered label exists |

Momentum and Lagrangian (step 2): for each model state whether a Lagrangian exists and whether total momentum is
conserved; for A-i compute the two-body momentum non-conservation in closed form.

## 3. Independent checks and twins

- Every SI number recomputed by a second script by a different route (closed form vs. numerical).
- G1 for A-iii: the leading finite-ell quadrupole and monopole terms computed by a radial Green's-function solve, and
  again by a second method (direct quadrature of the smoothing kernel or a scaling fit across ell); the l-selection
  argument (radial vector times P_l has divergence P_l only) checked numerically on a grid.
- G2: control C1 of Amendment 10 (registered isotropic gamma(y) at 1.2139/1.2592 debiased) reproduced; a Newton
  injection (B = 1) must return gamma-hat within 0.01 of 1 after debias.
- **Twins:** T1 the l-selection checker fed a field with an explicit P2 term must report Q2 != 0; T2 the wide-binary
  injection with the external argument removed (pure nu(y_i), no EFE) must move gamma_v by more than 0.03 and land
  outside the family's printed value; T3 the variational identity check fed a wrong field equation (projection S
  dropped from the environment term) must fail. Done only if the clean runs pass and every twin fails its check.

## 4. Verdict line

RESULT.md leads with one line: family **ALIVE** (model, gates passed, gates not evaluated) or **DEAD** (the first gate
that killed it and the number). A family passing G0-G2 is SURVIVOR PENDING AUDIT, never a find.

## 5. Standing rules

No home paths, personal names or e-mail addresses. Explicit-path commits only. Never rewrite history, never push.
Never touch `project_apeiron`, `closure_2026_12_02/`, `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/`.
At most 4 cores at nice 10. No network data fetch; literature look-ups PROVISIONAL unless the source text is read.
