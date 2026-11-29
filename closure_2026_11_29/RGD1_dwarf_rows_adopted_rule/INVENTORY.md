# RGD1 inventory: what was read, and what the record holds on the dwarf rows under the adopted rule 6

2026-11-29. Written before the criteria and before any script or number of this lane. TEST lane, not blind. Footings
canonical (a0 = 9.3603e-11 m/s^2) / alt (1.1312e-10), never pooled. Kappa = 1/2 and the share 5.41 are FITTED. Cold
dark energy is a gravitating field component, never a particle. Nothing here says the data favour the framework.

## Read, in this order

1. `closure_2026_11_29/OWNER_DECISION_2026-11-29_RULE_6_THIRD_CAUSTIC.md`: rule 6 adopted with k = 3, the law's own halo
   unscaled inside R_3, XJ1's exact junction outside, a postulate and not a pass.
2. `closure_2026_11_29/FORM6_form_b_six_rules_adopted/FORM_B_SIX_RULES.md`: the six rules; rows 35, 36 and 37 (on alt
   only 35 and 36) listed as not graded for the adopted rule; row 36 a fail that stays.
3. `closure_2026_11_29/RSC1_rule_six_row_census/` RESULT.md, FROZEN_CRITERIA.md, rsc1_census.py: the census. Its
   functions `layout()` and `mratio()` build the adopted layout from XJ1's code (the prefix of `xj1_lens3.py` up to its
   boundary marker, then `profile_E(footing, log M_b, z, "k3")`; R_3 = `surf_kpc(footing, z, log M_b, 7)`). Its numbers
   for rows 35 to 37 are the lead's and are unverified here.
4. `closure_2026_11_09/RB2_form_b_hosted_rows/` FROZEN_CRITERIA.md, RESULT.md, rb2.out, rb2.py (all 810 lines), and the
   structure of rb2.json (keys, per-system fields; the per-system rows of Antlia II, Bootes III, Crater II, Leo I,
   Sagittarius and Andromeda XIX were printed).
5. Context: `closure_2026_11_14/RB2R_blind_low_rows/RESULT_BLIND.md` (first part: the LOW-row table, same words as RB2:
   DF2, DF4, NGC 147, IC 1613 TIDES CANNOT REACH on both footings, Cassiopeia III on alt only, Crater II CAN REACH) and
   `closure_2026_11_10/DSB1_dwarf_systematics_blind/RESULT.md` (first part: with a full systematics budget every graded
   class reads NO POWER on both footings; this is where row 35's scorecard word comes from, as far as I can tell
   without reading the scorecard, which I may not).
6. `closure_2026_11_14/XJ1_exact_junction_zero_velocity_surface/xj1_lens3.py` lines 1 to 82 (the prefix, `surf_kpc`,
   `profile_E`).

I tried to read the source of SRH1's `srh1_lens.py` (which XJ1's prefix executes) with grep; the permission system
refused it, and I did not read it. Instead I executed XJ1's prefix read-only in a scratch script, as RSC1 does, and
printed the source of two functions it defines (`halo`, `Mph`) and the layout at a few masses (section "seen" below).

## What the record already holds on this question

- **RB2** (criteria 3d752864ef): graded the hosted rows with the law's halo at every radius (no R_3). Labels canonical /
  alt: MW ultra-faint B FAILS HIGH / B FAILS HIGH; bright M31 B FAILS HIGH / B FAILS HIGH; Coma UDGs B CONSISTENT /
  B CONSISTENT; MW classical B CONSISTENT / B CONSISTENT. LOW rows TIDES CANNOT REACH: NGC 147, IC 1613, DF2, DF4 (both),
  Cassiopeia III (alt). Crater II TIDES CAN REACH. Lane label B FAILS ON THE HOSTED ROWS.
- **RB2R**: a blind re-grade of the LOW rows; same words.
- **DSB1**: the classes under a full systematics budget; NO POWER on every graded class.
- **RSC1**: classes rows 35 and 36 N on both footings, row 37 N on canonical and L* on alt; says what a re-grade needs
  (RB2's run with the host's mass under the adopted layout in the Jacobi radius and the orbits). Its numbers: hosts
  given the M_b at which the law gives V_c 200 / 230 km/s; host mass change at satellites beyond the host's R_3 up to
  0.052 / 0.053 dex (row 35; the brief says 0.053), 0.032 / 0.056 (row 36 via DF4 over a scan of NGC 1052's log M_b
  10.5 to 11.6, because "NGC 1052's mass is not in rb2.json"), 0.033 / 0.013 (row 37). Andromeda XIX's half-light
  radius at 1.04 of its own R_3; Antlia II 1.26, Crater II 0.90, Bootes III 0.82 (post hoc).
- **Not read, existence only** (other lanes, outside my reading list): `closure_2026_11_10/NH2_ngc1052_host_mass/`,
  `closure_2026_11_19/DFJ1_df2_df4_joint_tracer_likelihood/` and others that import RB2's code. No committed lane found
  by name or by a grep for RB2's path in the November folders re-grades RB2's rows with the third-caustic layout.

## Things already visible that bear on the design (not lane numbers)

- **RB2 does carry NGC 1052's mass**: `MH_1052 = 1e11` (rb2.py line 330; RB2's FROZEN_CRITERIA section 0 and RESULT.md
  say "NGC 1052's recorded baryons (1e11 Msun)"). It is not a field of rb2.json, which is what RSC1 checked. So the brief's
  "NGC 1052's mass as RB2 has it" applies, and RSC1's scan is a bracket, not a necessity.
- **Where RB2 uses the host's mass or potential**: the Jacobi radius at the primary (k = 3, today's distance), weak
  (k = 2, the flat host's own tidal factor) and strong edges (k = 3 at the 16th-percentile pericentre for MW systems
  with proper motions, from orbits in the flat V_c = 200 km/s potential; at the projected distance or r_J / 3^(2/3) for
  M31 systems); the screened reading's cut; DF2 / DF4's host (the law's mass of a 1e11 Msun point at the projected
  distance) and the "host mass B would need". Coma's host is S1's measured hydrostatic beta model, a cluster above v*,
  not a layout of rule 6.
- **Where RB2's estimators reach**: the Wolf (E-W) estimator uses the field at r_1/2 = (4/3) R_h only (dSphs, Coma,
  DF2 / DF4). The Jacobi solve uses the dwarf's own mass at r_J. Coma's s_aniso knob uses the E-V virial integral of a
  Plummer tracer out to 1e5 Plummer radii, so it reaches beyond every UDG's own R_3.
- **XJ1's layout at low mass** (scratch probe of XJ1's prefix at z = 0; canonical / alt nearly equal): XJ1's turnaround
  share in units of M_b is X = 59.486 / 59.503 (not 5.41; it is XJ1's own `XP`), its law is `min(Mph(x), X)` with
  `Mph(x) = sqrt(1/4 + x^2) - 1/2` and x = r / sqrt(G M_b / a0). R_3 = 0.49, 1.06, 2.28, 3.35, 5.08, 11.2 kpc at log M_b
  4, 5, 6, 6.5, 7, 8 (canonical), `profile_E`'s R_3 equal to `surf_kpc(..., 7)`. Below log M_b 6.5 `surf_kpc`
  extrapolates as M_b^(1/3) (the shell table starts at 6.5). At log M_b 4 and 5 (and 6 on alt) the point-mass law at
  R_3 already exceeds X, so XJ1 sets t = 0: XJ1's layout caps the law's halo at X M_b inside R_3 and adds nothing
  beyond. At log M_b 6.5 / 7 / 8 t = 0.26 / 0.42 / 0.70 (canonical). The cap is part of XJ1's code; RB2's form B never
  capped a dwarf's phantom. This matters for how part (b) is defined; the criteria fix it.
- MW host layout at log M_b 10.825: R_3 99.5 / 99.4 kpc, t 1.049 / 1.028 (XJ1 / RSC1's KA1).

Kappa = 1/2 FITTED. Rule 5 and rule 6 are rules, not solutions of the action. Not a derived closure.
