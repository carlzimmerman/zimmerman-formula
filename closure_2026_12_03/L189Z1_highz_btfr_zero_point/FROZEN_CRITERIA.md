# L189Z1 FROZEN CRITERIA: form B's own BTFR zero point at z = 2.0 to 2.5 (the "L189 retained-halo correction")

Frozen 2026-12-03 (about 02:00 UTC), committed alone, before any script of this lane exists and before any number of
this lane's statistic has been computed. Footings canonical (a0 = 9.3603e-11 m/s^2) / alt (1.1312e-10 m/s^2), side by
side, never pooled. kappa = 1/2 FITTED. Adopts nothing. Light compute only (DR4CS1's shell build is running).

## 0. Why this lane

`prep_2026/a0z_crossscale/OBSERVING_CASE_A0Z_2026.md` (the L189 note of 2026-09-12 and PAPER14 v2 item 4) says the
framework's own zero point for the high-z lensed-rotator test (DOI 10.5281/zenodo.22563139; PAPER14 v2
10.5281/zenodo.22961490) is "not yet sharp": L189 added a 3e11 Msun retained cold halo around a 1e10 Msun-baryon
rotator at z = 2.5 (dark fraction 0.38 inside 3 kpc, +0.05 dex in velocity, +0.2 dex in mass). That halo came from
route E's cold sector, RETIRED by the owner on 2026-11-01
(`rebuild_2026_10_22/OWNER_DECISION_2026-11-01_RETIRE_COLD_SECTOR.md`). This lane computes the zero point of the form
that is adopted now.

## 1. Premise: what form B puts around a 1e8 to 1e10 Msun-baryon disc at z = 2 to 2.5

Read from `closure_2026_11_29/FORM6_form_b_six_rules_adopted/FORM_B_SIX_RULES.md` (rules 1 to 6),
`closure_2026_11_14/XJ1_exact_junction_zero_velocity_surface/COMPLETED_FORM_V2_CANDIDATE.md` and AMENDMENT_A5, the
owner's rule-6 decision of 2026-11-29, and RGD1 (`closure_2026_11_29/RGD1_dwarf_rows_adopted_rule/`):

- P1. **No separate retained halo.** Form B has no clustering cold sector beside the law. Rule 6: in a system slower
  than v*(z), "the cold component is the law's own halo, unscaled, inside the third caustic" R_3. Inside R_3 the
  dynamics IS the law g^2 / (a0 + g) = g_N with the law's own phantom; there is nothing to add. L189's +0.2 dex
  (a halo ON TOP of the law) does not exist in form B; counting it would count the cold component twice.
- P2. **Rule 5 (the hot share) does not apply.** It is the rule for hot systems. Membership is JNT2's: a system is
  slower than v*(z) when its lemma speed v_L = (10 G (1 + X) M_b H(z))^(1/3) < v*(z) = v*(0) / E(z),
  v*(0) = 668.5 / 807.9 km/s. Checked per target in the run (check M1); if any target is faster, it takes the
  reference layout at every radius and this is reported, not hidden.
- P3. **Beyond R_3: XJ1's exact junction, RGD1's reading B6 (graded here).** For r > R_3:
  m_cold(r) = m_law(R_3) + t [CR(r) - CR(R_3)], t = max(0, (X - min(m_law(R_3), X)) / (X - CR(R_3))), in units of
  M_b, with CR XJ1's reference (NFW shape, total X = 5.41 M_b at turnaround) from XJ1's own code (`halo`,
  `surf_kpc` column 7 = R_3, prefix of `xj1_lens3.py`, executed read-only the way RGD1 does). Where the law's
  phantom at R_3 already exceeds X, t = 0 and the cold mass stays m_law(R_3) beyond R_3. Inside R_3: the law,
  uncapped. **C6** (XJ1's literal cap, m_law -> min(m_law, X) inside R_3 too) is reported beside it, in no word.
- P4. **a0(z) = kappa c sqrt(G rho_DE(z))**, two cases: (Lambda) flat, w = -1, a0(z) = a0(0); (DESI) the DR2 band as
  the Cycle 7 draft's (A'): from the repo file `sonnet55_push/puzzle_32pi/p13c_desi_dr2_chains_a0z.csv`, the 68 %
  envelope of the three SN-anchored fits (DESI+CMB+Pantheon+, +Union3, +DESY5): lower = min q16, upper = max q84,
  centre = median of the three q50, linear in z between tabulated rows. Known answer: at z = 2 the envelope is
  -0.099 to -0.029 dex (the draft's quoted band), within 0.0015.
- P5. **Layout geometry held at the built shells.** R_3, r_M, the reference CR and X are XJ1's (built with constant
  a0). Under the DESI case only the law's a0 moves. Reported variant (no word): R_3 scaled by (a0(z)/a0(0))^(-1/2)
  as r_M would scale.
- P6. **Not included, stated:** any external-field term (rule 4 as written has none); non-circular motions,
  inclination, lensing errors (they belong to the measurement budget, not to the zero point); a disc-thickness or
  non-spherical correction beyond the stated baryon model.

## 2. The baryon model and the estimator

- Baryons: an exponential disc of total M_b with effective radius r_e (R_d = r_e / 1.678); g_bar(r) = G M_b(<r) / r^2
  with the disc's enclosed (cylindrical-shell) mass, the spherical-equivalent reading the ledger's gbar_over_a0 uses
  to first order. The same g_bar enters the local law and form B, so the approximation affects the shift only through
  the curvature of the law and m_law(R_3).
- m_law(r) = (g_law(g_bar(r)) - g_bar(r)) r^2 / (G M_b), g_law = g_N / 2 + sqrt(g_N^2 / 4 + a0(z) g_N).
- The statistic is PAPER14's: the a0 an observer infers by inverting the law at the measured radius,
  a0_inf = g_obs (g_obs - g_bar) / g_bar, with g_obs = form B's g at r_meas;
  **Delta = log10[a0_inf(z) / a0(0)]** (0.00 constant scale; LCDM's emergent scale +0.23 to +0.46 at z = 2.5;
  a0 proportional to H(z) +0.58).
- Also reported, same sign convention as Delta (positive = faster than the local law): dlogV|M = log10 of form B's
  V(r_meas) over the local law's V at a0(0), same M_b and r; dlogM|V = log10 of the baryonic mass the local law at
  a0(0) needs to give form B's V at r_meas (same disc shape) over the true M_b.
- Targets (the proposal's four; values from `prep_2026/a0z_crossscale/highz_target_ledger_verified_2026.py`, its own
  `gate()` bracket logic executed read-only): OLAS M0717-02064 (z 2.07), OLAS M1149-00683 (z 1.68, below the window,
  computed at its own z), SL2S 0217 (z 1.844, computed at its own z), A1689B11 (z 2.54, control). Each at the four
  ledger corners (M_b lo / hi) x (r_meas lo / hi), with r_e = the published size where the ledger has one, else
  the ledger's vdW14 r_e; r_meas = the published R_out where the ledger has one, else 2 and 3 r_e (the ledger's
  bracket). Each target also at z = 2.07 and 2.5 (fixed masses, moved redshift).
- Grid: log M_b 8.0, 8.5, 9.0, 9.5, 10.0, 10.5 x r_meas 1, 2, 3, 5, 8 kpc (r_e = r_meas / 2.5) at z = 2.07 and 2.5.
- Delta under (DESI) = Delta(Lambda) layout effect plus the a0(z) shift, computed jointly (not added).

## 3. The rivals and the funnel

- LCDM emergent scale at each z: PAPER14 / MNRAS v2 `paper_numbers.py` S4 law R(z) = E^{4/3} [c^2/f(c)](z) /
  [..](0), copied (not imported), over c_DM14 and c_D08, M = 1e11 and 1e12 Msun, dlogc in {-0.11, 0, +0.11};
  band = [min, max]. Known answer K-L: at z = 2.5 the band edges are within 0.02 of +0.23 and +0.46. If K-L fails,
  the lane uses PAPER14's quoted +0.23 / +0.46 at z = 2.5 and says so.
- a0 proportional to H(z): log10 E(z) with the same OM, OL (known answer: +0.58 at z = 2.5 within 0.01).
- Funnel: sigma_f = 0.10 dex (three galaxies, the PAPER14 v2 decision) and 0.13 dex (the original per-object figure).

## 4. Words (per footing, per a0(z) case; never pooled)

For each footing and each case (Lambda, DESI-centre, DESI-upper edge), take Delta_B = the LARGEST form-B Delta over
the in-window targets at their own z (M0717-02064 and A1689B11, all corners) and over the grid at z = 2.5;
gap = (LCDM lower edge at z = 2.5) - Delta_B.

- **SEPARATES** if gap >= 2 x 0.13 = 0.26 dex.
- **SEPARATES AT 0.10 ONLY** if 0.20 <= gap < 0.26.
- **DOES NOT SEPARATE** if gap < 0.20.
- Separately, the shift itself: **FORM B ZERO POINT = 0.00** if |Delta| <= 0.01 dex at every in-window target corner
  (Lambda case); otherwise **FORM B ZERO POINT MOVES**, with the range quoted.
- Same words vs a0 proportional to H(z) (gap = log E(2.5) - Delta_B).

## 5. Checks (all printed; any FAIL is reported in RESULT.md, nothing hidden)

- K1: XJ1 reader: surf_kpc column 7 at (z = 2.2, log M_b 10.45) equals the shell file's R_3 (21.65 / 21.62 kpc)
  within 1e-9 relative.
- K2: inside R_3 (and Lambda) form B's Delta is 0 to 1e-12 (the law exactly).
- K3: R_3 -> infinity reproduces the law at every radius; R_3 -> 0 reproduces the pure reference junction.
- K4: deep limit: a point-mass-like disc at g_bar << a0 gives a0_inf = a0 exactly under the law.
- K-D: the DESI envelope known answer of P4.
- M1: every target slower than v*(z) (P2).
- Independent check (second path): a separate script written from this file only, in SI, with its own
  exponential-disc mass, its own NFW reference rebuilt from XJ1's stored (X, x_s, x_ta, r_M) printed by the main run,
  and its own inversion; agreement on every target corner within 1e-3 dex.
- Twins that bite: (T1) R_3 replaced by R_fold (RGD1's wrong twin) must move at least one in-window Delta by more
  than 0.005 dex or the lane says the layout cannot be told from the law here; (T2) the L189 retired halo
  (3e11 Msun NFW, c from c_DM14 at z = 2.5, added on top of the law) must give Delta >= +0.1 at a 1e10 Msun,
  3 kpc rotator (it reproduces L189's claim); (T3) a mutated inversion (a0_inf = g_obs^2 / g_bar) must fail K4.

## 6. What this lane cannot do

It does not test form B; there is no data. It gives the number form B predicts for the PAPER14 statistic and whether
the frozen funnel still separates form B from LCDM's prediction. Rule 6 stays a rule (not derived); R_3 is a lane's
construction (FLD1 shells), not derived from the action.

kappa = 1/2 FITTED. Footings never pooled. Rule 6 stays ADOPTED. Adopts nothing.
