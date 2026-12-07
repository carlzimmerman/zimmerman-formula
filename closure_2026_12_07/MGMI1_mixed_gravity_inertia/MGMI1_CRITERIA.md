# MGMI1 criteria, stages 1-2 (FROZEN; committed alone before any eta number)

Lane: cell O1 of FPP1 (`closure_2026_12_07/FPP1_first_principles_phase0/FPP1_AXIOM_MATRIX.md`), the mixed modified-gravity /
modified-inertia (MG-MI) family. Opened on the owner's "open the mixed MG-MI lane" (2026-12-07), relayed by the
coordinating session. Id check: MGMI1 has no directory, file or commit on the record.

kappa = 1/2 FITTED. Footings never pooled: canonical a0 = 9.3603e-11, alt a0 = 1.1312e-10 m/s^2. Form B, rule 6 and P9
stay ADOPTED. Not theory closed. Adopts nothing. Stage 3 (thin-disc tilt) gets its own criteria file, frozen and
committed alone after stage 2's words and before any tilt number.

**Not blind.** My hand estimate before freezing: the KiDS lensing RAR allows only eta <~ 0.05-0.10; at such eta the
canonical tilt stays near the MG end (~+0.16), so the lensing window and the tilt window do not overlap on the canonical
footing. This expectation is written here so it can be wrong in public.

## Stage 1: the family (what is assumed)

Source: M. Milgrom, arXiv:2610.21699v1, read in full (HTML). His AQUAL-like family, Eqs. (40)-(44):
- gravity: div[mu_G(|grad phi|/a0) grad phi] = 4 pi G rho (Eq. 41); in 1-D (spherical) |grad phi| = g_N nu_G(g_N/a0) (42);
- inertia: on ideal circular orbits a mu_k(a/a0) = |grad phi| (Eqs. 31-32), a = V^2/r; written a = g_phi nu_k(g_phi/a0);
- eta in [0, 1] is the scaling dimension of the deep-MOND limit (DML): nu_G^D ~ y^((eta-1)/2) (Eq. 29), mu_k^D ~ x^eta (36).
  eta = 0 is AQUAL (pure MG), eta = 1 is pure MI.
Milgrom fixes neither interpolating function. **This lane's one-parameter choice (an assumption, not his):**
- nu_G(y) = nu(y)^(1 - eta), with nu(y) = 1/2 + sqrt(1/4 + 1/y) the standing law (STANDING.md item 1);
- s(y) = y nu_G(y) (= g_phi/a0 in 1-D); nu_k(s) = nu(y(s))^eta, with y(s) the inverse of s(y);
- mu_G(x) = y(x)/x (so x mu_G(x) = y, Eq. 42 inverted).
Then in 1-D: a = g_N nu_G nu_k = g_N nu(y) exactly for every eta (Milgrom's Eq. 44 with the standing nu). In the DML,
nu ~ y^(-1/2) gives nu_G ~ y^((eta-1)/2) and nu_k ~ s^(-eta/(1+eta)), matching Eqs. (29) and (36). So eta here is
Milgrom's eta.

**Lensing assumption (not in Milgrom's paper, which is non-relativistic):** light follows the metric, and the metric's
Newtonian potential is the gravity sector's phi. So g_lens = |grad phi| = nu_G g_N (1-D), g_dyn = nu g_N, and
M_lens/M_dyn = nu_G/nu = nu^(-eta). No relativistic completion is built; c_T, GW and PPN gamma are OPEN, not graded.

Not graded (stated only): non-circular orbits (the inertia sector is a time-nonlocal functional with no general form;
eccentric orbits, vertical oscillation, pressure support and wide binaries need it), the external-field effect.

## Stage 2: symbolic and lensing gates (eta grid 0.00 to 1.00 in steps of 0.01; per footing, never pooled)

- **S0 well-posed.** For each eta, s(y) = y nu(y)^(1-eta) and a/a0 = y nu(y) strictly increasing on y in [1e-10, 1e10]
  (log grid, 4001 points). Word WELL-POSED / NOT for the family.
- **S1 circular-orbit law.** max |nu_G(y) nu_k(s(y)) / nu(y) - 1| over the y grid and all eta <= 1e-10 (numerical inverse
  of s(y) by interpolation in log space, then checked by root polish). Word EXACT / NOT EXACT (1-D only; in discs the
  orbit sees |grad phi| of the exact field, which stage 3 solves).
- **S2 DML.** Log slopes at y = 1e-8: d ln nu_G / d ln y = (eta - 1)/2 and d ln mu_k / d ln x = eta, each within 1e-3.
  Word MATCHES MILGROM / DOES NOT.
- **G5 (literal).** GTL1 LEDGER G5: "light and matter see one potential ... M_lens / M_dyn = 1 to 6.5e-5". Here
  M_lens/M_dyn = nu^(-eta) identically, so G5 read literally FAILS for every eta > 0. Printed (with nu^(-eta) at
  y = 0.1 and 1) beside the lensing window, not used to set it: G5 carries no observational line in the record
  (GTL1: "no line quoted for these numbers").
- **L1 = G11c D1 (KiDS-1000 isolated lenses, R <= 0.31 Mpc).** V3W W3's machinery (`rebuild_2026_10_22/V3W_v3s_weak_spots/
  w3_lensing.py`'s D1 block: F2's `stack_model`, CENTRAL0, primary radii, GLS, scaling by sqrt(chi2/dof), systematics
  M* +-0.2 dex and cold gas +-0.2 dex) re-run with F2's `AQ.nu_simple` replaced by nu_G. A(eta) = Delta Sigma_obs /
  Delta Sigma_mixed. PASS iff |A(eta) - 1| <= 2 sigma_tot(eta) (V3WC:95's rule, GTL1 G11c).
- **L2 = G11c D2 (GH1 matched hosts, 50-300 kpc), PROXY.** GH1's work file (`gh1_esd.npz`) is not on disk, so the mixed
  prediction cannot be recomputed on GH1's hosts. Proxy: r(eta) = GLS amplitude of Delta Sigma_mixed against Delta
  Sigma_law on the D1 stack at 0.05 <= R <= 0.30 Mpc (all four mass bins, D1 covariance), and A_D2(eta) = A_D2,law /
  r(eta), sigma_D2(eta) = sigma_D2,law / r(eta), with V3W's D2 values (canonical 0.9741 +- 0.2483, alt 0.8900 +- 0.2272)
  and V3W's one-sided 0.10 photo-z allowance (A may be up to 10 % low). PASS iff within 2 sigma (V3WC:95). Marked PROXY.
- **L3 = KiDS-1000 lensing RAR** (Brouwer+2021 official release, the P2 concordance loader of
  `prep_2026/mi_lensing_final/confront.py`, full covariance, rail g_bar >= 1e-13). Model g_lens = nu_G(g_bar/a0) g_bar
  (1-D, as the RAR conversion assumes). Delta chi2(eta) = chi2_rail(eta) - chi2_rail(0). PASS iff Delta chi2 <= 4
  (one parameter, 2 sigma). Full range and a profiled +-0.3 dex amplitude are printed as information only.
- **Lensing window W_L (per footing):** the largest eta_max such that every grid eta in [0, eta_max] passes L1, L2 and
  L3. Each gate's own window is printed. eta = 0 is AQUAL, which passes by the record's own words, so W_L always contains
  0; the question is how far it reaches.
- **Solar System (SS).** For each eta, the anomaly a - g_N at y = 1e3 ... 1e8 (circular orbits), and its split: gravity
  sector (what light sees) (nu_G - 1) g_N, inertia sector a - nu_G g_N. Compared with the record's rows, quoted verbatim
  in the result: STANDING.md liability 0 (inner-planet bound delta A_R <= 3.66e-14 m/s^2, Earth, Pitjeva EPM2004 via
  Sereno & Jetzer 2006) and AZ12 (Saturn, Z = 6.98 / 11.33). Word per footing: FAILS UNSCREENED if a - g_N exceeds
  3.66e-14 m/s^2 at Earth's g_N (5.93e-3 m/s^2) for every eta; otherwise the eta range that passes. Neither sector of the
  family screens; a screening length (form B's L*) is an added ingredient, outside this lane, stated as such.

## Controls (before any word)

- **KL0 (eta = 0):** D1 A reproduces V3W's committed A (canonical 1.128998..., alt 1.034652... from `w3_lensing.json`) to
  1e-6, and nu_G = nu, nu_k = 1 to 1e-12.
- **KL1 (loader):** my RAR loader reproduces confront.py's own chi2(F=1) and chi2(MI) on the rail for both its footings
  (its old relation nu = sqrt(1 + 1/y) and its model_MI, imported read-only) to 1e-6, and hence its Delta chi2 +722 / +754.
- **KL2 (eta = 1):** nu_G = 1 to 1e-12 (Newtonian lensing); its Delta chi2 is printed beside the record's +722 / +754
  (which used the old relation and the MI stress dressing, so the numbers need not agree; they must both be >> 4).
- **MUTATE twin:** (M1) lensing sees nu instead of nu_G: L3 Delta chi2 = 0 and the window reaches 1, so eta_max must
  change (bites); (M2) nu_k = nu^(eta/2): S1 must read NOT EXACT. The twin writes `mgmi1_MUTATE.*` and exits 1 if it
  does not bite.
- **Lean:** `MGMI1.lean` certifies the graded integer comparisons as printed (decide, the record's pattern), and the
  identity (1 - eta) + eta = 1 behind S1; `MGMI1_MUTATE.lean` states a planted false comparison and must fail.

## Stage 3 trigger

Stage 3 runs on a footing iff eta_max >= 0.01 there. Its criteria (which eta values are solved, controls eta = 0
reproducing QX8/QX11 and eta = 1 reproducing the algebraic law +0.020 / -0.020, words G10b PASSES / FAILS inside the
window) are frozen in a separate file before any tilt number.
