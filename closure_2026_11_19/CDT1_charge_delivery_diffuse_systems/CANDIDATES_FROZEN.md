# CDT1 candidates, FROZEN before any graded number (2026-11-19)

TEST lane. Every candidate below is a **candidate, NOT ADOPTED**. Adopts nothing, relabels nothing, changes no scorecard
word. kappa = 1/2 FITTED; not theory closed. Cold dark energy is a gravitating field component, never a particle.
Footings canonical (a0 9.3603e-11) / alt (1.1312e-10 m/s^2), never pooled. Not blind: UDP1, HIW1, U320, LTH1 numbers
were read before this file was written.

## 0. What form B's delivery rules give (the derivation, quoted)

- Rule 5 (`closure_2026_11_10/THEORY_ASSEMBLED_2026-11-10.md` l.19-23): "A halo is made of the charge its region
  brought: for a galaxy ... 59.5 M_b at every mass (PD1) ... Around a galaxy the charge follows the law until it is
  used up ... A body that brought no charge has no halo."
- So at radius R the boost fraction is f(R) = 1 for R < R_cap and the halo is a fixed charge Q beyond it:
  g(R) = g_N + min(g_law - g_N, G Q / R^2), Q = X M_b, X = 59.5. In the deep limit the law's charge inside R is
  ~ sqrt(M_b a0 / G) R, so R_cap ~ X r_M with r_M = sqrt(G M_b / a0). The only variables are M_b and R / r_M.
- The fold (`fable52_push/FLD1_fold_reach/RESULT.md` l.10, l.39 and table): every SPARC last radius lies inside R_fold
  (worst 0.47); R_fold = 21 / 46 / 62 kpc at log M_b 8 / 9 / 9.4, R_cap = 23 / 73 / 116 kpc. The diffuse systems' data
  radii (<= 12 kpc) sit inside both. A delivery front, at the record's own reach, gives f = 1 there; the time variable
  enters only through R_fold(z), which today exceeds the data radii, so delivery time cannot bite at z = 0.
- The flow (`closure_2026_11_14/CSD1_charge_delivery_at_the_caustic/RESULT.md` l.16-18, l.41): the clock's own flow
  delivers 1 to 7 % of the law's charge (S-seed), rising as M_b^0.17 and with time, at every mass. Taken as f it is
  universal and would put SPARC on Newton (the record's SPARC pass needs f ~ 1), so it is excluded by the control before
  grading. The reference layout (S-ref, l.13 and l.18) holds 0.44 to 1.67 of the law's charge, UNDER at low mass:
  the one mass-dependent shortfall the record holds.
- Debris (rule 5, last sentence; CFG655 / CFG441): f = 0 for a body that brought no charge. It is binary and needs an
  outside label; isolated gas-rich UDGs carry none, so it is not graded here.

Hence the record's machinery can only make f depend on **M_b, R / r_M, the counting X, and which baryons count**.
Surface density, size at fixed R / r_M, and gas-disc age do not enter it.

## 1. Candidates (each one principle, no per-object number)

- **C1, own-share counting (candidate, NOT ADOPTED).** A system's charge is what its own baryons carried, the cosmic
  5.41 per unit baryon (RB1's hot-branch count), not the Lagrangian share: Q = 5.41 M_b; law until used up.
- **C2, reference-supply fraction (candidate, NOT ADOPTED).** The boost is scaled by the charge the reference layout
  supplies: f = min(1, s_1(M_b)) with s_1 = CSD1 S-ref D_1 at z = 0 for the footing (`csd1_ref.out` lines 15-33),
  linear in log M_b, clamped to the table ends (log M_b 8 and 11.5). Applied as a uniform fraction at every radius
  (the reading that maximises the deficit inside caustic 1; the cap reading is weaker).
- **C3, charge travels with the collisionless component (candidate, NOT ADOPTED).** Only the stars count as having
  brought charge (the Bullet-row decoupling of charge and gas): Q = 59.5 M_*; law until used up. For dispersion rows
  (no gas in UDP1) this equals rule 5 as it stands.

Reference arm (not a candidate): R0 = rule 5 with Q = 59.5 M_b (form B as is).

## 2. Application (fixed)

- UDP1 rows: g_N, g_law (form B incl. tidal cut), g_obs and R exactly as `udp1.py` builds them (its code executed, not
  edited). Capped g = g_N + min(g_B - g_N, G Q / R^2). M_b, M_*: UDP1's own (dispersion rows: M_b = M_*; HUD / FRIDA /
  AGC 114905 / Sextans A: UDP1's stars + gas; SPARC: 0.5 L_3.6 + 1.33 M_HI, per point over UDP1's last three points).
- HUD / FRIDA corrected values: the observed-side shift of HIW1 central (D_B_can_central - D_B_can_udp1, by name) is
  added to every model's residual (the prediction side of HIW1 equals UDP1's).
- U320: the sealed prediction table (v_newton, v_law per footing) on the observed curve; M_* = 10^8.31, M_b = M_* +
  1.33 x 10^8.96. Inner = R <= 2.5 kpc, outer = 5 to 11.4 kpc, median ln(V_obs / V_model).
- LTH1: SPARC dwarfs as `lth1.py` selects (V_flat < 80, i > 30, Q 1-2), Y_d 0.5, e_act 0.01 as LTH1; per galaxy
  median log(V_obs / V_model) at R < 2 R_d, then the median over galaxies. M_b = 0.5 L_3.6 + 1.33 M_HI.

## 3. Grading (fixed before any number)

Per footing, per candidate:

- **Low family** = HUD (HIW1-corrected, 105), FRIDA (corrected, 9), AGC 114905, the six LOW dispersion rows (Crater II,
  NGC 147, IC 1613, DF2, DF4, PUDG_R16), U320 inner. "Moves" = HUD and FRIDA medians each close >= 50 % of their gap to
  zero (no overshoot past +0.10), AND U320 inner median closes >= 50 %.
- **Controls** (class medians in dex): SPARC control, MW satellites, M31 satellites, LG field, cluster UDGs (stars),
  LTH1 SPARC inner. A control holds if |median_new| <= |median_R0| + 0.05.
- **Words:** MOVES THE LOW FAMILY, CONTROLS HOLD / MOVES THE LOW FAMILY, BREAKS A CONTROL (name it) / DOES NOT MOVE THE
  LOW FAMILY (HUD median shift < 0.05 dex) / PARTIAL (anything else).
- A word holds only if both footings give it; otherwise NO VERDICT (FOOTING).
- **Known answers:** Q -> infinity and f = 1 reproduce UDP1's D_B per row to 1e-3 dex (both footings) and U320's
  sealed law; f = 0 reproduces UDP1's D_N.
- **Mutation:** kernel nu = 1 (udp1's --mutate path, LTH1/U320 Newton column): every candidate must collapse onto
  Newton (max |D_cand - D_N| < 1e-6) -> no hidden boost in the candidate code.
- **Reported, not a word:** a matched-control diagnostic: for each HUD, the SPARC control rows within 0.3 dex in M_b and
  0.15 dex in R / r_M; median D_B of HUDs vs their matched SPARC rows. If they differ by > 0.3 dex at matched (M_b, R/r_M),
  no rule in the variables of section 0 can serve both.
