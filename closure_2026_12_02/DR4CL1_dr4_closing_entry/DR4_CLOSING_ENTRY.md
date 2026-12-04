# DR4CL1: the Gaia DR4 release-day closing entry (DRAFT for BCS1)

**DRAFT, written at the owner's request ("Yes, write it", 2026-12-02). Not adopted. Nothing is added to the bounded
closure statement (`closure_2026_11_15/BCS1_bounded_closure_statement/`) until the owner approves it, and BCS1's
adopted text is not edited by this file.**

An assembly. It computes nothing, freezes nothing, relabels nothing and adopts nothing. Each verdict below is the word
its own lane printed under criteria committed before that lane's data, with the origin commit beside it. Footings are
canonical (a0 = 9.36e-11 m/s^2) / alt (1.13e-10 m/s^2), side by side, never pooled. kappa = 1/2 and 5.41 FITTED. Rule 6
stays ADOPTED. Cold dark energy is a gravitating field component, not a particle. Nothing here says the data favour the
framework or LCDM.

## 1. The day in one paragraph

Gaia DR4 does not separate form B from LCDM. Every Milky Way test written for the day reads level, or within about 3
sigma for both sides, and a search for a sharper DR4 test (alone or with outside data on the same objects) found none
that reaches 3 sigma with a computable form-B prediction. Form B and LCDM both predict Newtonian wide binaries; the DR4
wide-binary fit sits 2.7-3.0 sigma above both before its systematic error, and a post hoc check finds the same excess
already present below 2 kAU, where both predict Newton. The 250-500 pc replication (DR4CS1) reads UNDECIDED: a
smaller excess, about 2 sigma above Newton and about 2 sigma below the 250 pc size. No 5-sigma no-go for LCDM survives its escapes; its sharpest sore spot is FIRE-2's dwarf RAR slope (3.2 sigma on
the slope, 1.9 after look-elsewhere), where form B passes. Form B's
relativistic family stays open only through rule 6; without rule 6 it is empty.

## 2. Lane verdicts (release day, 2026-12-02)

| Lane | What it tested | Word (as frozen) | Origin commit |
|---|---|---|---|
| Release session, DR4RES1 early note | DR4 wide-binary gamma-hat (registered chain) | gamma-hat 1.1375 +- 0.0475 canonical / 1.1575 +- 0.0487 alt; form B's 1.000 at +2.67 / +2.99 sigma_tot, "not a kill"; NO LABEL until sigma_sys | DOI 10.5281/zenodo.24760341 |
| DR4SX1 (post hoc, information only) | the same excess outside 2-30 kAU | EXCESS ALREADY PRESENT BELOW 2 kAU: +0.0377 +- 0.0063 (6.0 sigma) at 0.3-2 kAU against +0.0545 +- 0.0090 at 2-30 kAU | 99d19911ec |
| DR4CS1 (2026-12-03) | replication on 13,111 new pairs at 250-500 pc | UNDECIDED both footings: gamma-hat 1.0525 +- 0.0365 canonical / 1.0450 alt; +2.00 / +1.6-1.8 sigma above the shell's Newton reference, -1.66 / -2.1-2.3 sigma below the 250 pc size; neither REPLICATED nor NOT REPLICATED | 395f188704 |
| ASX1 (2026-12-03, post hoc, information only) | the excess against angle, AU and star properties, 0-250 and 250-500 pc | angle/AU test NO WORD (twins failed; rule alone UNDECIDED); star properties ARTEFACT FINGERPRINT at 7-10 sigma: the excess sits in fainter, redder, higher-RUWE, larger-parallax-error stars at fixed separation and distance; brightest third about +0.01 +- 0.009, near Newton ; test 2b (scan columns): ARTEFACT FINGERPRINT for astrometric_excess_noise (z 11.2), ipd_gof_harmonic_amplitude (7.8), astro_scanangle_sig35 (7.8), astro_scanangle_red_chi2 (7.1), phot_g_scanangle_sig24 (4.7); NO TREND for scan_direction_strength_k1-k4: the excess follows poor single-star fits, not the scan law | ba7a311a06, 0c26329317, d53d39fcfb |
| AST1 (2026-12-02/03, post hoc, information only) | Astra's ideas against the DR4 result | one screen length cannot unscreen the 5-30 kAU pairs and keep the outer globulars (Delta chi2 +18.9 / +21.2); unregistered: low-mass half excess exceeds high-mass by +0.061 +- 0.019 at fixed s (independent re-check: 7 of 7 bins, tracks absolute not apparent magnitude) | 154af786f4 |
| WMC1 (2026-12-03, post hoc, information only) | does DR4's own dynamical-mass offset (BMS1 r(M_G)) explain AST1's mass split? | NO WORD (twins T1 7/10, T2 3/10 miss their marks); rule alone EXPLAINED: D +0.061 -> -0.002 (R 6.2 sigma); rests on BMS1's 8-9 M_G bin extrapolated to 61.5 % of pairs; overall excess level unchanged (+0.045) | 2fc45e0a74, 1244d0a30d |
| GFC1 (2026-12-03/04) | globular outer/inner PM-dispersion excess against the Galactic field (form B REST slope 1, Newton = LCDM = form B MOVE slope 0), 27 DR4 cones | frozen NEITHER / NEITHER, but it measures field stars (membership found the cluster in 7 of 25 cones); post hoc mixture A1 NOT EVALUABLE; information union of 22: slope -0.13 +- 0.45 / -0.14 +- 0.38 (at Newton's 0; 2.5 / 3.0 sigma below REST's 1 before the chi2/dof 9 scatter, about 1 sigma after) | b2ec9fa111, 8c2f5642fd, 9a8927f9f8, a8080beeca |
| GFC2 (2026-12-04) | GFC1 re-frozen on the same 27 cones (not blind): core-anchored mixture (PM, parallax, CMD), King reference, REML scatter, twins with real field stars | UNDECIDED / UNDECIDED, all gates PASS: slope -0.18 +- 1.19 / -0.17 +- 1.01 (s_int 0.084); membership now holds in all 22 fitted cones; King takes the common offset from -12.9 % to -4.6 %; post hoc twins: a cluster-dependent upward offset (+0.13 to +0.30) in six field-dominated cones, the size of the scatter | 41456a1bfd, 4f2e29929d, see GFC2 RESULT |
| RPC1 | Newtonian control: registered method on 3,327 DR4 close resolved pairs | PRIMARY PASS (gamma_th 1.070, gamma_fl 0.955 inside 0.95-1.05); secondary UNDECIDED (gamma_mix 1.058 +- 0.019) | dd8b86a7fc |
| BMS1 | DR4 dynamical masses and an nss_multiplicity companion veto | mass scale r = 0.958 +- 0.010, gamma-hat shift +0.0003 / +0.0016; veto shift 0.00 / -0.10 sigma_fit; twins fail their strict rules (reported) | c59caa83c0 |
| QAC1 | Sun's acceleration from the DR4 quasar glide, g_R = 2.668 +- 0.120e-10 m/s^2 | form B EXCLUDED, LCDM predicted halo CONSISTENT, PREDICTED HALO PREFERRED, both footings | 42c023a3c1 |
| QAC1 red team (information only) | glide against direct V_c^2/R0 | glide 20-28 % above every direct value (2.7-3.9 sigma) for every model; read against direct V_c, LEVEL | d0c6e2e6b4 |
| KZD1 | self-built vertical K_z(R, z) from DR4 | NO VERDICT for form B, LEVEL against LCDM's predicted halo, every row, both footings; no DR3 rehearsal (D11) | 7402e3ec54, 64e6181bfd |
| OCR1 | outer curve: RR Lyrae halo slope 20-80 kpc; Cepheid disc | H1 LEVEL (FRAGILE) both footings (s = +0.090 +- 0.063; BHB route -0.157 +- 0.053 disagrees at 3.0 sigma, frozen BHB run pending); Cepheids NO VERDICT (DR4 parallax zero point 0.044 mas below DR3) | 7b61219860 |
| DRX1 | search: DR4 plus outside data for a sharp split | nothing reaches 3 sigma; nothing reaches 2 sigma with a computable form-B prediction; globular-cluster gate FAILS (ceiling 2.25 / 2.68 sigma) | d313e0f688, e86736bca4, de7682b2aa |
| RPS1 | relativistic parameter space against between-regime data combinations | OPEN / OPEN, nothing pinned; adopted point killed by BBN and the forest (carried from KD1, FLH1); ACTION_ONLY (no rule 6) EMPTY / EMPTY | 8104001d5b |
| LNG1 | the strongest no-go for LCDM after its escapes | NO 5-sigma no-go; best El Gordo 3.5-4.6 after look-elsewhere (form B no better); RAR slope TENSION (consistent), form B passes | 50d3fc2621 |
| LNG2 | RAR slope and scatter jointly against published hydro suites (FIRE-2 m11, NIHAO / EAGLE published numbers) | LCDM TENSION (consistent), FRAGILE: FIRE-2 m11 slope 0.243 against SPARC 0.605 (z_S -3.22), z_joint 3.23, 1.92 after look-elsewhere (variant V2 reaches 3.11); NIHAO and EAGLE open escapes (slopes unpublished); form B PASSES both footings (z_joint 0.48 / 0.57) | be1123f43b, cd96c7f8da |

## 3. What the day settles

1. **DR4 cannot separate form B from LCDM in the Milky Way.** The frozen forecasts said so before the data (KZD1
   0.0-0.5 sigma, OCR1 0.6-0.7, QAC1 1-3, BMS1 and RPC1 0 by construction), and the data agreed.
2. **No theory broke.** LCDM: no 5-sigma no-go after escapes. Form B: excluded only where the data are off for every
   model (the quasar glide), and on the wide binaries it carries the same 2.7-3.0 sigma as LCDM.
3. **The wide-binary excess points at the data.** It is already present below 2 kAU (DR4SX1, post hoc), where form B,
   LCDM and the bare law all predict Newton; the companion veto and the mass recalibration do not remove it.
4. **Completing the relativistic theory is a derivation problem, not a data problem.** Rule 6 holds the family open;
   no data combination on the record pins it or replaces it.

## 4. What would change it

- The registered sigma_sys and label for the 250 pc DR4 wide binaries (release session); DR4CS1 did not replicate
  or refute the 250 pc size.
- Published low-acceleration RAR slopes for NIHAO and EAGLE (LNG2's open escapes), or the FIRE-2 m12 set.
- OCR1's frozen BHB run (the two halo routes disagree at 3.0 sigma).
- A derivation of rule 6, or physics that does its job.
- Same-object slip or E_G, a powered a0(z) sample, or the screening test outside 24-90 pc (RPS1).

## 5. Owner decisions this entry does not take

Whether to add it to BCS1 as a dated note; whether BMS1's 0.012-0.013 mass term enters the wide-binary sigma_sys;
which screening reading (CQ2 REST or MOVE) governs; any deposit.
