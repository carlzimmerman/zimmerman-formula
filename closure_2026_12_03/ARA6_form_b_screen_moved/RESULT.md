# ARA6 result: moving the registered screen length does not fit DR4 and keep the Solar System and globular clusters

**Verdict (criteria 491272356b): NO, on both footings, for both registered screens.**
- **Form B's own screen (v3s Lstar).** DR4 wants Lstar of about 0.09 pc (canonical 0.089, Delta chi2 <= 4 band
  0.061-0.130 pc; alt 0.091, band 0.075-0.133 pc). The planets need Lstar >= 9.98 pc (Mars) and the outer globular
  clusters need >= 21.68 / 22.85 pc (>= 2.93 / 4.40 pc on the loosest M/L prior). **DR4 and the planets cannot be met
  together: about a factor 110 in Lstar (Mars anomaly 1.3e4 times its bound at Lstar-hat). DR4 and the globular floor
  miss by a factor 244 / 252 (33 / 49 on the loosest prior).**
- **The derivation chain's heat filter (Amendment 14's xi).** DR4 wants xi of about 0.009 / 0.011 pc (band 0.0049-0.0149
  / 0.0074-0.0164 pc), below the Solar-System floor 0.0243 / 0.0268 pc. **DR4 and the Saturn-monopole gate cannot be met
  together: a factor 2.7 / 2.4 in xi, and the gate then fails by 8.1 / 7.1 times its bound (2.9 / 3.0 times even at
  the band's top edge).** The chain also has no globular-cluster row; at any xi much smaller than a cluster it is
  unscreened there, and the stand-in row (D10, Lstar = 0) fails by Delta chi2 19.3 / 21.1. That was already true at the
  registered floor.
- Everything fitted to DR4 here is post hoc. Nothing here confirms or supports any theory. Form B stays the adopted form,
  and this lane adopts nothing. kappa = 1/2 FITTED. Footings never pooled.

## 1. Map: what sets each end of each registered screen

| screen | end | value (canonical / alt) | set by | file : line |
|---|---|---|---|---|
| v3s Lstar (form B) | lower, binding | 21.68 / 22.85 pc | outer globulars, Pal 4 and Pal 14 (SPS M/L, E_mid) | `doors_push_2026_10_22/D10_native_Lstar/README.md`:9, 18, 20; `covariant_push_2026_10_22/V3S_FINAL_VERDICT_2026-10-24.md`:17 |
| | lower, loosest prior | 2.93 / 4.40 pc | the same clusters with MF-slope M/L | D10 README:12 |
| | next lower | 9.98 pc | planets, hedgehog G M_sun/Lstar^2 (Mars 0.173 of its bound at 24 pc) | `covariant_push_2026_10_22/C6_literal_cassini/README.md`:45-46 |
| | Cassini Q2 | <= 0.069 / 0.063 pc | Route N, reported only | C6 README:49-50 |
| | upper | none | dwarfs do not pin it | `rebuild_2026_10_22/X27_joint_lstar_band/README.md`:1, 25 |
| chain xi (Amendment 14) | lower, binding | 0.02428 / 0.02683 pc | Saturn monopole (phantom mass inside Saturn's orbit) at g_ext 2.00e-10 | `real_research/derivation_chain_2026/FP7_aqual_type_repair.py`:650-681, `.out`:98-109; `FP14_zero_knob_core.py`:107 |
| | upper | ~100 pc | disc scales, inherited | `FP14_zero_knob_core.py`:110 |
| | template grid | starts at the floor, so W5's fit is clipped there | `closure_2026_11_25/DR4BR1_outcome_branch_registry/dr4br1_name.py`:38-42 |
| | ceiling 1.0725 / 1.0900, kill 1.157 / 1.174 | gamma-hat at the floor (+3 sigma_tot) | `prep_2026/gaia_dr4_prep/PREREGISTRATION_DR4.md`:1424-1436, 1471-1473 |

The brief describes the chain as form B's. In the record they are two different laws. The chain is a two-field AQUAL
with the J_P2 kernel and a double heat filter. Form B's action is v3s, a khronon whose grad-div stiffness has length
Lstar. Both are reported here. The question the owner asked is answered by S1.

## 2. DR4 fits (7 registered r_b bins, no offset; r_b = 0 gives chi2 27.67)

| screen | footing | length-hat | chi2 | Delta chi2 <= 1 | Delta chi2 <= 4 | gamma-hat at the length (frozen estimator) | template, 2-3 ... 20-30 kAU |
|---|---|---|---|---|---|---|---|
| chain xi | canonical | 0.0090 pc (1,857 AU) | 2.08 | 0.0067-0.0110 | 0.0049-0.0149 | 1.0525 (kappa 1.022) | .021 .040 .057 .062 .063 .062 .062 |
| chain xi | alt | 0.0110 pc (2,270 AU) | 2.08 | 0.0100-0.0135 | 0.0074-0.0164 | 1.0850 (kappa 1.015) | .019 .041 .066 .078 .082 .081 .081 |
| v3s Lstar | canonical | 0.0887 pc (18,300 AU) | 5.38 | 0.073-0.089 | 0.061-0.130 | 1.1575 (kappa 0.983) | .012 .025 .046 .069 .098 .125 .148 |
| v3s Lstar | alt | 0.0906 pc (18,700 AU) | 6.46 | 0.091-0.110 | 0.075-0.133 | 1.1775 (kappa 0.980) | .012 .026 .047 .073 .105 .139 .169 |

At the registered floor, the chain gives chi2 14.29 / 13.07, matching W5. At its globular floor v3s gives 27.67, which
is Newton. DR4's pooled gamma-hat is 1.1375 +- 0.0475 / 1.1575 +- 0.0487. The chain's continuation fits the binned
shape but passes through the estimator at 1.05 / 1.09, because the anchored kappa absorbs part of its nearly flat
boost. The v3s continuation fits both the shape and the pooled number.

**Caveats on the fits (both make the lengths LABELLED, not settled):**
- **Chain: LINEAR-ONLY.** Below the floor the templates use XR22's exact linear kernel, which is the path XR22 itself
  uses wherever it has no 3-D table. At the floor, the linear template lies above the 3-D nonlinear one by 0.0004 to
  0.003 per bin (chi2 13.38 against 14.29). A 3-D nonlinear solve at 0.012 pc did not finish one pair in 5 minutes at
  5 GB (box at the N = 231 cap), so it was stopped. At xi-hat the nonlinear correction is NOT COMPUTED. It lowers the
  boost at small s (XR22 H3).
- **v3s: LINEAR-RESPONSE OUTSIDE VALIDITY.** At Lstar-hat, epsilon is 0.72 / 0.61 for a 2.5 Msun pair, against CQ2's
  validity line of 1e-4 and this lane's 0.1. The template is the radial monopole only; the anisotropic part is not
  injected (as in CQ2). Neither caveat touches the gate failures. Those are factors of 100 to 10^4 in quantities
  computed far from the wide binaries.

## 3. Gates at the fitted length

**Solar System.**
- **v3s.** The hedgehog anomaly at Lstar-hat is G M_sun/Lstar^2 = 1.77e-11 / 1.70e-11 m s^-2. That is Mars 1.27e4,
  Saturn 2.6e3 and Earth 2.0e3 times their bounds (the bounds implied by C6: Mars 1.40e-15, Saturn 6.9e-15, Earth
  8.6e-15 m s^-2). At the band's top edge it is still 5.9e3 / 5.7e3 times Mars's bound. FAIL.
- **v3s, Cassini Q2.** Lstar-hat lies above C6's reported Cassini floor (0.069 / 0.063 pc), so Q2 is not the binding
  gate. The lower part of the canonical band (0.061 pc) lies below it, where Q2 is NOT COMPUTED. ARA2's AQUAL Q2
  solver was not adapted to the screened kernel, for lack of time.
- **Chain.** FP7's committed table, log-log interpolated at g_ext 2.32e-10, the less strict of its fields:
  - canonical at xi-hat: Q2 4.2, Saturn monopole 8.1, sunward anomaly 3.0 times their bounds. FAIL. The canonical
    xi-hat 0.0090 lies 10 % below the table's smallest xi; the value is a two-point log-log extrapolation.
  - alt at xi-hat: 3.5 / 7.1 / 2.7 times the bounds. FAIL.
  - The binding field 2.00e-10 is stricter, so these are lower limits on the failure.

**Globular clusters.**
- **v3s.** Lstar-hat is below the D10 floor by a factor 244 / 252, and below the loosest-prior floor by 33 / 49.
- **The row that applies.** With Lstar or xi at 0.01-0.1 pc, far below the cluster radii (tens of pc), the clusters
  are unscreened. D10's Lstar = 0 row then applies: chi2 19.76 / 21.59 against Newton's 0.50 (Pal 4 13.8 / 14.4, Pal 14
  5.9 / 6.6). FAIL by Delta chi2 19.3 / 21.1.
- **Chain.** For the chain the same row is a STAND-IN: the simple-mu kernel in place of the chain's J_P2, both
  deep-MOND at x_e 0.07-0.21.

**Other rows** (V3S_FINAL_VERDICT section 2; FINAL_FORM_B table). SPARC RAR, MeerKAT, isolated groups and LG dwarfs,
tidal dwarfs / DF2 / DF4, GW / binary pulsars (c_T = c), static BH / NS and the constraint algebra are all UNCHANGED
BY L: each probes scales above 1 kpc or a sector independent of the static stiffness, so none is within a factor 10 of
the fitted lengths. Not recomputed.

## 4. Questions for the record, not claims

1. **The globular floor.** D10 builds it from an isotropic Jeans model on the monopole, static external-field
   embedding, Plummer = light, SPS M/L for Pal 4 / Pal 14, and f_b = 0.3. The MF-slope prior alone moves it to 3-10
   pc. Would orbital phase, a moving (not static) embedding, anisotropy or tides move Pal 4 / Pal 14 by a factor of
   order 100 in Lstar? Even if they did, the planets still need Lstar >= 10 pc.
2. **The planetary bound.** A 0.09 pc screen gives a nearly uniform ~1.8e-11 m s^-2 anomaly inside the planetary
   system. Is there any reading of the v3s hedgehog (V3S-MOVE: "a moving binary carries no hedgehog") under which the
   Sun's hedgehog is absent while a wide binary's is present? CQ2's MOVE reading removes both.
3. **The chain.** Its floor is set by the Saturn monopole inside 10 AU. A length 2.5 times shorter fails it by about
   8 times. Is there a footing on which the chain's filter length depends on the source, which FP14 X3 found must be
   constant across the Solar System (|d ln xi / d ln g| bound)?

## 5. Checks and twins

- **ara6.py: 8/8 PASS.**
  - K0: the DR4 r_b read from file.
  - K1p: population bit-identical.
  - K1: linear table equals XR22's (0.0).
  - K2: sepbins at 0.3 pc equals XR22's (0.0).
  - K3: the 3-D floor template equals the committed T_S (0.0).
  - K4: Route F equals CQ2 (0.0).
  - K5: rho^2 F reaches c0lin to 0.4 % / 0.3 %.
- **ara6_si_recheck.py, K6: ALL PASS.** It independently recomputes the planet ratios, the Mars floor, epsilon and the
  unit chain.
- **Twins, all three bite:**
  - T1 (source-only filter) fails K1 (max |d| 5.8e-2), exit 1.
  - T2 (Route F prefactor L instead of L^2) fails K4, exit 1.
  - T3 (AU 1 % off) fails K6c and K6d.

## Files

`FROZEN_CRITERIA.md` (491272356b, alone), `ara6.py`, `ara6.out`, `ara6_results.json`, `ara6_si_recheck.py`,
`ara6_si_recheck.out`, `ara6_si_recheck_TWIN_T3.out`, `ara6_TWIN_T1.out`, `ara6_TWIN_T2.out` (and their json).
Scratch (git-ignored): `real_research/data/widebinaries/dr4_extract_bulk/ara6/`. Compute: single thread, a few
minutes. The 3-D probe was stopped at 5 GB.
