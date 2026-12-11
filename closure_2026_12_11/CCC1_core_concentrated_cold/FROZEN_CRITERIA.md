# CCC1 FROZEN CRITERIA: a core-concentrated cold component, gated off in galaxies

Written and committed alone, before any CCC1 script or number. Carl's decision (2026-12-11). Information only: adopts
nothing, changes no gate word. kappa = 1/2, 5.41 and L* FITTED. mu_K/H = 1.72 is not used. Footings never pooled
(canonical a0 = 9.3603e-11, alt a0 = 1.1312e-10 m s^-2). No network; only inputs already on disk; no raw data
committed. Cold dark energy is the record's gravitating field component, never a particle.

## 0. Starting point, and what was seen before freezing

MMR1 (`closure_2026_12_11/MMR1_missing_mass_ratio/RESULT.md`, origin f97f4708a3) found that form B's law on the baryons
alone matches SPARC (R 0.98 / 0.90), the KiDS isolated lenses (1.05 / 0.96) and the KiDS G11a windows (1.06 / 0.96), and
falls short only in the centres of the most massive systems: SLACS inside R_E (1.86 / 1.79 Chabrier, 1.17 / 1.13
Salpeter), X-COP inside R500 (1.64 / 1.52), the G13a inner band (2.47) and the top mass tercile at about 2 Mpc (1.56).
Rule 6 lays its charge out toward r_ta, the opposite place.

Seen before freezing: MMR1's RESULT, criteria, departures, scripts and logged outputs (including its law-only G13a
cells and its law-only KiDS W1 grade 113.74 / 126.79); the record lanes named in section 1; the loaders and graders
named in section 5 (code only). No CCC1 quantity has been computed: no gate value, no core mass, no fit.

## 1. Step 1: what action (A) allows (record reading, no new computation)

Question: can (A) put cold charge in the centres of massive systems while keeping it out of galaxies?

**Answer: NEW ASSUMPTION.** The shape is derivable; the gate is not; every route inside (A) to a gated core is either
forbidden or a closed class.

1. **Shape: derivable.** In the held class the lock gives the carrier as rho = rho_0 - (m/K)(Phi - Phi_0)
   (`held_affine`, FDP1 A2, `closure_2026_12_10/FDP1_field_depletion_cost/A2/RESULT.md`). A held carrier is densest
   where the potential is deepest, so (A)'s own held cold component is centre-concentrated and keyed on potential
   depth. Self-consistently its profile has the Helmholtz core pi/mu (`helmholtz_core`, `core_radius`, FXG13 A5).
2. **Gate: not in (A).** m is one constant, uniform in space (FDP1 A1's correction), and the law holds on a region iff
   mu_K = 0 there (FPC1 `ND_cold_iff_muK_zero`, `L5_cold_forces_zero`; `CLOSED_CHAIN.md:64`). At one m the held carrier
   sits in every deep well, galaxies included: that is this lane's MUTATE (section 6). Switching it off in galaxies
   needs a keyed stiffness; the record closed the potential-depth key (PJ1, `closure_2026_11_08/PJ1_potential_gated_jeans/
   RESULT.md`, FAIL / FAIL, 0 of 756 cells), local-density keys (OSP2), the velocity key (STV1) and the time and
   expansion keys (CTS1/SHL1, TKS1, FLK1). The size alone also conflicts: a core inside SLACS's R_E (~5 kpc) needs
   pi/mu <= 5 kpc, mu >= ~630 per Mpc, in the same class of massive galaxy whose KiDS halo needs mu <= 1.00 / 0.765 per
   Mpc (capped hosts, KHL1).
3. **Transport: forbidden.** Cold cannot gain charge inside a shell that free-falls with the matter, for any W (FDP1 A1);
   transfer from the field is forbidden (FDP1). Free fall itself is ungated: its cusp in every galaxy is excluded
   (DCS1 primary EXCLUDED: G10a, G11a, G13a, KiDS RAR) and at full budget it breaks the cluster inner band (CCB1:
   G-IN-Mall -0.50 -> -13.4 / -11.5).

So nothing in (A) forbids a phenomenological core as a statement about where mass sits, but (A) cannot produce one
that is absent from galaxies. The gate is a new assumption. **The gate variable named here is the depth of the
baryonic central potential**, v_Phi = sqrt(-Phi_b(0)), because the held relation keys cold density on Phi.
A bracket gate on M_b,tot is graded beside it (section 4).

## 2. Model (one footing at a time)

Dynamical (= lensing, no slip) mass:

    M_model(<r) = M_b(<r) nu(G M_b(<r) / (r^2 a0))  +  g M_c(<r)                (primary, additive reading)
    M_c(<r)     = eta M_b,tot r^2 / (r + a)^2,   a = s r_M,   r_M = sqrt(G M_b,tot / a0)   (Hernquist)

nu(y) = 1/2 + sqrt(1/4 + 1/y). Two parameters, eta >= 0 and s > 0. g in {0, 1} is the gate (section 4).
M_b,tot is MMR1's V1 per set: SPARC 0.5 L[3.6] + 1.33 M_HI (node Upsilon for the mutant, section 6); SLACS M_* (per IMF);
KiDS 10^LM of the bin (DCS1's RAR convention) or the harness's bin mass 10^(lmG_med + 0.095 + fe FIMF) (G11a);
clusters (G13a chain) M_b(<R500) from the chain's own profile; X-COP M_b(<R500) = M_gas + M_star at x = 1.0 of the
record's X-COP rows.

Bracket L (law-source reading): M_model = M_s nu(G M_s/(r^2 a0)), M_s = M_b(<r) + g M_c(<r). Refit under the same rule.

Projected sets use the cylinder mass of the same 3-D profile (SLX1's `cyl`). With g = 0 or eta = 0 the model is MMR1's
law-only model exactly (check K-zero).

## 3. Budget (relation to 5.41 and to FDP1)

The core is drawn from the system's own cold share inside r_ta (CCB1's mass conservation: the medium inside r_ta is
5.41 M_b). Since transfer from the field is forbidden (FDP1), the core must fit inside that share:
M_c = eta M_b,tot <= 5.41 M_b(<r_ta). Because M_b,tot <= M_b(<r_ta), eta <= 5.41 is sufficient (Lean, section 6).
Reported as BUDGET MET / BUDGET EXCEEDED for the fitted eta; EXCEEDED makes the word carry "(OVER BUDGET)".
The remainder of the share, 5.41 M_b(<r_ta) - M_c, is not placed in any graded window here (as in MMR1's law-only
baseline). This is a limit: where the remainder sits is not graded; G11a under rule 6 says it cannot sit at 1-3 Mpc
around the KiDS lenses.

## 4. The gate

Gate variable v_Phi = sqrt(-Phi_b(0)) from the baryons alone (Newtonian), per object:

| set | v_Phi |
|---|---|
| SPARC (every galaxy the G10a grader loads, QX8's loader) | v^2 = int_0^R_last V_bar^2 / r dr + V_bar(R_last)^2 at the Upsilon = 0.50 node (bulge as the loader), V_bar^2 = GB r; below the first point V^2 taken linear in r (contributes V_1^2 / 2) |
| SLACS (SLX1's 70 lenses) | numeric Phi_b(0) of SLX1's own de Vaucouleurs 3-D profile (M3D) with M_*(IMF) and R_e (V band) |
| KiDS bins (Brouwer RAR and G11a) | SLACS's own least-squares line log v_Phi = alpha + beta log M_* (Chabrier, 70 lenses) at the bin's UPPER edge log M_* = 10.3, 10.6, 10.8, 11.0 (B21 edges, KRR1 EDG); bracket K2: the line plus 2 x its rms scatter |
| HUDs (the G10c set, LAW1's `rows`) | sqrt(G M_b / (R / 10)), R the G10c row radius (an upper estimate: an exponential disc has -Phi(0) = G M / R_d, with R_d >= R / 10) |
| G13a clusters (ZN4 chain) | v^2 = G [M_b(r_1) / (2 r_1) + int_r_1^r_max M_b / r^2 dr + M_b(r_max) / r_max] on the chain's own radius grid |
| X-COP (the 7 clusters with measured stars, the X-COP line's rows) | same formula on the record's M_gas(r) + M_star(r) profiles, over the radii where both are finite |

**Threshold, anchored in advance (not fitted):** v_th = the largest v_Phi over the galaxy controls (SPARC, KiDS bins,
HUDs), per footing (v_Phi does not depend on the footing; the threshold is the same on both). g = 1 iff v_Phi > v_th.
By construction g = 0 on every galaxy control. Bracket GM: the same rule on M_b,tot (threshold = the largest M_b,tot
over the galaxy controls; KiDS bins at 1.4 x 10^upper edge).

A must-fix object with g = 0 keeps the law-only model; the set is graded as it stands.

## 5. Parameter rule and grading

**Primary rule (hold-out decides the word):** fit (eta, s) on X-COP alone, per footing: minimise the sum of d^2 over
the X-COP line's rows (7 clusters, x = 0.1, 0.2, 0.3, 0.5, 0.7), d = log10(M_HSE / M_model) (the record's X-COP grader,
CS2's rows, `rebuild_2026_10_22/XH1_xcop_native_rule/xh1_tail.py`), eta in [0, 20], s in [0.01, 10] (log grid, then
bounded refinement). The gate is applied in the fit (clusters below v_th keep the law). Then predict, with no refit,
every other set.

Bracket P2 (information only, no word): fit (eta, s) on G13a's canonical h0672 f* 0.034 cell (minimise the sum of Z^2
over its 15 keys) and predict SLACS and X-COP.

| set | grader (record's own) | FIXED / NOT BROKEN iff |
|---|---|---|
| **must fix** SLACS | SLX1's per-lens z with B -> B + g M_c,cyl(R_E) / (M_* M2D(R_E/R_e)), V band; Chabrier primary, Salpeter bracket | SLX1's word FORM B MATCHES (abs median z <= 1) |
| **must fix** X-COP | the X-COP line, d over the 35 rows | abs(mean) <= 0.05 and rms <= 0.10 (in-sample under the primary rule: printed "fitted") |
| **must fix** G13a | ZN4's chain via OTA1's driver with MMR1's substitution, source Mb nu + g M_c (bracket L: (Mb + g M_c) nu(...)); all four cells f* 0.034 / 0.0615 x h0672 / h0686 | all 15 keys abs(Z) <= 2 in all four cells. Also printed: the line (G-OUT-M3 in all four cells) and the inner band G-IN-Mall |
| **must not break** SPARC / G10a | QX8 grader as DCS1 runs it (Upsilon nodes refit, pooled weighted rms), model f_law(GB) + g G M_c / r^2 | word unchanged from the law alone (line 0.0660) and rms not above the law-only rms + 0.002 |
| **must not break** KiDS isolated RAR | DCS1's Brouwer Fig 9 grader (4 bins, full covariance), point baryons | word unchanged from the law alone and chi2 - chi2_law <= +9 |
| **must not break** KiDS G11a W1 | G11R1's harness (MMR1's hook), NS["M3_formB"] = Mb (1 + Xlaw(r/r_M)) + g M_c(r) | chi2 - chi2_law <= +9 (the law alone already FAILS the 73.68 line: 113.74 / 126.79) |
| **must not break** raw K1000 W1 | FXG11's raw row | run only if some KiDS bin has g = 1; else identical to the law alone by construction (Lean `gate_zero_model_eq`) |
| **must not break** G-MID-b, G-OUT-all | inside G13a's 15 keys | abs(Z) <= 2 in all four cells |
| **must not break** HUDs (G10c) | none run | g = 0 on every HUD => identical to the law alone (G10c no worse); if any HUD has g = 1, G10c is NOT EVALUABLE here |

## 6. Words (per footing; the Step-1 word NEW ASSUMPTION is printed in front of every word)

- **CORE COLD FIXES <sets> WITHOUT BREAKING <controls>**: at least one must-fix set FIXED, every control not broken.
  The sets not fixed are listed after "; NOT FIXED <sets>". X-COP counts as fixed only "(fitted)".
- **FAILS (<which>)**: no hold-out must-fix set (SLACS, G13a) FIXED, or any control broken (named).
- **FORBIDDEN BY (A) (<proof>)**: not reachable here (section 1 says NEW ASSUMPTION); kept for completeness.
- **NOT EVALUABLE (<why>)**: a K0 below fails, or a must-fix set cannot be computed.

Suffixes: **FRAGILE** if a bracket changes the word: Salpeter (SLACS), bracket L (law-source reading, refit), bracket
K2 (KiDS gate +2 sigma), bracket GM (mass gate); **(OVER BUDGET)** per section 3; **(MUTATE DOES NOT BITE ON SPARC)**
per section 7.

## 7. Checks

- K0-SLACS: SLX1 medians of F_* B 0.5367 / 0.5588 (Chabrier), 0.8571 / 0.8836 (Salpeter), canonical / alt, to 0.002.
- K0-KiDS: unpatched harness chi2 199.1117588282 / 195.8266541520 (rel 1e-9); law-only W1 113.74 / 126.79 (to 0.01).
- K0-G13a: the LAW chain reproduces MMR1's logged LAW cells (every key's Z in `mmr1_clusters.json`, f* 0.034 and 0.0615)
  to 1e-6; base G-OUT-M3 Z 4.408134 / 4.073681.
- K0-X-COP: the record's base line mean 0.0129 (to 1e-4) through the record's grader; the law-only line printed.
- K0-SPARC: MMR1's median R 0.982 / 0.904 from the same loader; DCS1's law-only G10a rms and KiDS RAR chi2 reproduced.
- K-zero: eta = 0 gives the law-only numbers exactly in every grader.
- K-cyl: numeric Hernquist cylinder mass against the closed form, to 1e-3. K-Phi: numeric Phi(0) of a Hernquist sphere
  against G M / a, to 1e-3.
- **MUTATE** (one-sided, from a computed value): the gate forced on in every galaxy (g = 1 for SPARC, KiDS, G11a) at
  the primary fitted (eta, s). BITES iff G10a FAILS its line (rms > 0.0660) on both footings. If it does not bite, the
  word carries "(MUTATE DOES NOT BITE ON SPARC)". KiDS RAR and G11a under the mutant are printed.
- **Lean** (`CCC1.lean`, `lake env lean`, standard axioms only, zero sorry; lakefile re-read and not edited unless
  needed): `gate_zero_model_eq` (g = 0 or eta = 0 => model = law), `core_bounded` (0 <= M_c(<r) <= M_c and monotone),
  `budget_sufficient` (eta <= 5.41 and M_b,tot <= M_b(<r_ta) => M_c <= 5.41 M_b(<r_ta)), `threshold_excludes`
  (v_th = max over a finite control set => g = 0 on every control). MUTATE twin: g = 1, eta > 0 => model = law; must
  fail to compile.
- Peak RSS 4-6 GB at most; one chain at a time; nice.

## 8. Limits (stated now)

- The gate is a new assumption, not (A); a pass says where a core would have to sit, not that (A) makes it.
- Spherical, isolated law, no external field (as MMR1). KiDS stacks have no sizes: their gate comes from SLACS's own
  relation (K2 bracket for compact lenses).
- The remainder of the 5.41 share is not laid out or graded.
