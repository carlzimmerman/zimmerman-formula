# QW6_G16_AXI2D · FROZEN CRITERIA (committed alone, before any script, number, result JSON or build output exists in this folder)

Lane QW6_G16_AXI2D, qwen_4_push wave 2026-12-12. Neon priority 1 (`qwen_4_push/neon_suggestions/03_NEXT_DISPATCH_QUEUE.md`,
lane 1; `01_BREAK_THE_14_OF_17_CEILING.md` N3). The question, the model, the thresholds, the controls, the twins and the
words below are frozen here. Committed alone first. Information only; adopts nothing; changes no gate word.
kappa = 1/2, 5.41 and L* FITTED. Footings never pooled: canonical a0 = 9.360324825027975e-11 m/s^2,
alt a0 = 1.1312035414413022e-10 m/s^2, reported separately everywhere. No network. No fabricated numbers;
an honest FAIL is a deliverable.

## 1. Question

Neon N3 asserts that the record's EXISTING `F[C,Q]` (astra_63_push/THEORY.md), solved in axisymmetric 2D `(R,z)` on
the Milky Way disc with `mu = 198/Mpc` (`lambda_mu = 1/mu = 5.05 kpc >> h_z`), rounds the flat carrier halo and so
fixes G16 (vertical `K_z`, pulsar accelerations) WITHOUT regressing G12 (the sealed Milky Way rotation curve / LFL1)
and without touching G10a. Zero new parameters. Does it?

## 2. The record's F[C,Q], frozen

From `astra_63_push/THEORY.md` (read-only; the record's non-held local system, `T = 1 + Q`, `x = r/r_M`,
`r_M^2 = G M / a0`, `eta = mu r_M`):

    (N1) p = (Q - C)/x^2,   |p| < 1
    (N2) a_c/a0 = p/(1-|p|) - T/x^2
    (N3) rho = C_r/(4 pi r^2/M)
    (N4) C_rr - 2 C_r/r = -mu^2 (Q - C)/(1-|p|)
    (N5) (C_r/(mu^2 r^2))_r = -W'(p) = -p/(1-|p|)          [the F[C,Q] Euler equation]
    F[C,Q] = int [ (dC/dx)^2/(2 eta^2 x^2) + x^2 W((Q-C)/x^2) ] dx,  W(p) = -|p| - log(1-|p|).

The 1D record member (QW5_INNER_MATCH, six cells, `log10 M_b = 10.75`, `z = 0.3`, annulus `[0.12 x_ta, 3.5 x_ta]`,
`C = 0` at both faces, the record's fitted charge) is a read-only INPUT and the 1D control (C3).

**The axisymmetric lift is the lane's modelling step, frozen here (DEPARTURES D1).** The record defines F[C,Q] only in
1D spherical symmetry; it contains no 2D EL and no 3D density law. Two models are frozen:

- **M1 (primary, N3's own reading).** N3 states the 2D carrier operator as
  `(-nabla^2 + mu_lin^2) rho_c = source`, a spatial low-pass with response `mu^2/(k^2+mu^2)`. Frozen literally:
  solve `(-nabla^2 + mu^2) rho_c = mu^2 rho_ph` on the meridional half-plane `(R >= 0, z >= 0)`, with `mu = 198/Mpc`,
  Neumann symmetry at `R = 0` and `z = 0`, Dirichlet `rho_c = 0` at the outer faces. `rho_ph` is the phantom (dark)
  density of the record's EXACT 2D field on McMillan (2017) baryons (PSR1's AQUAL solver, `mu_law(x) = x/(1+x)`,
  `div[mu_law grad Phi] = 4 pi G rho_b`, a0 per footing): `rho_ph = rho_tot - rho_b`,
  `rho_tot = div(grad Phi)/(4 pi G)`. The total field is `g_tot = g_b + g_c`, `g_c` the Newtonian field of `rho_c`.
  Zero new parameters (mu is the record's MKV1 benchmark; the baryons are the census). This is N3's mechanism,
  graded as N3 states it. **A1: M1 is a linearization/reading of F[C,Q], not its nonlinear EL; the strict-EL result is
  M2 and is reported separately (gate G5).**
- **M2 (strict EL, diagnostic + admissibility gate).** The 2D axisymmetric lift of (N4) that reduces EXACTLY to (N4)
  under spherical symmetry:
  `dC_ss - (2/s) dC_s + (1/s^2) dC_tt + mu^2 s^2 W'(p) = 0`, `p = (Q-C)/(s^2/r_M^2)`, `s = sqrt(R^2+z^2)`,
  the EL of `F_2D = int int [ (grad C)^2/(2 eta^2 s^2) + s^2 W(p) ] (dR dz)/s`. Source: the equivalent enclosed clock
  charge read from the actual flattened Newtonian field, `Q = (s/r_M)^2 |g_b,N|/a0` (equals `M_b(<s)/M` for spherical
  sources; carries the disc's shape). Solved on `s in [3 kpc, 250 kpc]` with the 1D critical solution as the inner
  Dirichlet face (the inner 3 kpc is outside the admissible domain; see below). A `|p| < 1` violation on the solved
  domain is an inadmissibility finding. No free parameter.

## 3. The proxy q_rho (frozen)

    q_rho(R_sun) = rho_c(R = 0, z = R_sun) / rho_c(R = R_sun, z = 0),     R_sun = 8.122 kpc,

the axis ratio of the carrier density at the solar circle (the density proxy for the vertical-to-radial force
anisotropy: a flattened carrier produces the excess vertical force; a spherical one q_rho = 1). Reported beside it,
as diagnostics only: the force ratio `K_z^tot(R_sun,1.1)/g_R^tot(R_sun,0)` scaled by `R_sun/1.1`, and the ratio
`K_z^model(R_sun,1.1)/K_z^round(R_sun,1.1)` against the LFL1 predicted halo. `q_rho` is evaluated from the model's own
density on the production grid, footings separate.

## 4. Data and anchors (all in-repo, read-only)

- **K_z:** `real_research/data/mw_kz11_bovyrix2013_table3.tsv` (Bovy & Rix 2013, 43 MAP rows, `|z| = 1.1 kpc`);
  chi2 with the table's own errors E1 and with E2 (5 % of K added in quadrature) beside. Record anchors:
  exact field K_z(R0) = 90.0 / 94.8 and the measured 66.4 +- 2.2 (CFG514; G16 row: exact field 2.0 errors
  canonical / 3.9 alt from the K_z row).
- **G12 / LFL1:** the LFL1 bands at R0 / 20 / 30 / 40 / 50 / 60 kpc (form B canonical 217.6-234.7 / 193.9-204.8 /
  184.7-193.8 / 179.4-188.0 / 176.1-184.5 / 173.9-182.1; alt 222.9-240.0 / 200.9-212.0 / 192.1-201.5 / 187.0-195.9 /
  183.8-192.4 / 181.6-190.1), and the DESI DR2 III (DW1) anchors: M(<80 kpc) = 6.36 +- 0.50 e11, absolute A = 1
  predictions 5.69e11 (canonical) / 6.22e11 (alt), profile chi2/dof 0.26 / 0.22, A* = 1.325 +- 0.035 / 1.145 +- 0.033,
  item-35 rotation-curve amplitude 1.254-1.309 / 1.152-1.208.
- **Pulsars:** PSR1's committed 69-row compilation, the 55 measured rows in
  `closure_2026_12_07/PSR1_pulsar_line_of_sight_accelerations/psr1_measured.csv` with `psr1_positions.csv`;
  `Delta a = [g(P) - g(Sun)] . n`, n from the Sun to the pulsar, m/s^2, positive away from the Sun (PSR1's own
  definition and sign). The DPS1 (Donlon 2025) catalogue values are outside the repository; the lane states that
  absence and does not invent them.
- **The record's own 1D numbers:** QW5_INNER_MATCH's stored member (`QW5_INNER_MATCH_results.json`, six cells) and
  PSR1's `psr1_fields/` exact-field tables.

## 5. Gates and the frozen verdict

All gates per footing, never pooled. Measured value and threshold printed separately.

- **G1 · q_rho.** PASS if `q_rho in [0.80, 1.00]`; the kill line `q_rho < 0.70` is FAIL.
- **G2 · K_z (G16).** Report K_z(R0, z) at z = 0.2/0.5/1.0/1.1/1.5/2.0 kpc, the 43-row chi2 (E1, E2) and the
  K_z(R0,1.1) value against 66.4 +- 2.2. PASS if the model's K_z(R0,1.1) is within 2.0 errors of the measured value
  (a stricter line than the record's exact-field 2.0-error anchor is NOT claimed; the anchor is printed beside).
- **G3 · G12 (no regression).** FAIL (regression) if ANY of: (a) M(<80 kpc) at A = 1 is outside 2 sigma of
  6.36 +- 0.50 e11; (b) the one-amplitude DESI profile chi2/dof exceeds 2x the record's value (0.26 canonical /
  0.22 alt); (c) A* is outside 2 sigma of 1.325 +- 0.035 / 1.145 +- 0.033; (d) V_c(R0) leaves the LFL1 form B band of
  that footing by more than 5 km/s. PASS if none fires. The model's V_c is computed from the total in-plane force,
  V_c^2 = R |g_R(R,0)|, at the LFL1 radii; the DESI comparison uses M_dyn(<R) = R V_c^2/G at the 13 tabulated radii
  (spherical-equivalent; stated).
- **G4 · Pulsars (G16-P datum).** chi2/N over the 55 measured rows and the max |standardised residual|, per footing;
  PASS if the RMS standardised residual is < 2.0. The DPS1 data are absent (stated); no number is quoted from memory.
- **G5 · The record's F[C,Q] itself.** (a) the 1D control C3 must PASS (our independent solver reproduces the stored
  QW5 member on the annulus to 1e-6 relative); (b) the M2 strict-2D run must be ADMISSIBLE: `|p| < 1` at every solved
  node. If either fails, the lane cannot claim the record's F[C,Q] does the work; the word carries "M1 only".
- **Controls (must all PASS before any word):** C1 `mu -> 0` reproduces the record's exact field (the PSR1 AQUAL
  solution) to 1e-6 on the grid; C2 a spherically-symmetric phantom's 2D smoothed field reproduces the 1D spherical
  convolution to 1 %; C3 the strict-1D solver reproduces the record QW5 member (C(0.8 x_ta), C(x_ta)) to 1e-6;
  C4 the q_rho proxy reads < 0.70 on the record's exact field and 1.00 on the round LFL1 halo (both footings);
  C5 grid ladder: q_rho, K_z(R0,1.1), V_c(R0) change < 2 % between the two finest grids.
- **Twins (each must FAIL on content, exit nonzero against its frozen check):**
  - **T1 flatten-to-1D:** replace `rho_ph` by its spherical average (same total mass) before smoothing; the frozen
    test it attacks is G2/G3: the flattened twin must fail the K_z datum (K_z(R0,1.1) outside 2 errors) or the G12
    band, else the criteria are wrong and DEPARTURES records it.
  - **T2 drop-the-carrier:** `rho_c = rho_ph` (no smoothing); must fail G1 (`q_rho < 0.70`).
  - **T3 swap-footings:** run the canonical pipeline with the alt a0 and label it canonical; must fail the footing
    check (the output's a0 tag and the footing's own anchors).
  Each twin has a control that runs the same code with the mutation undone and PASSES.
- **Frozen verdict.** **PASS** iff G1 (q_rho in [0.80,1.00]), G2 (K_z within 2 errors), G3 (no regression),
  G4 (pulsar RMS < 2), G5 (record F admissible + C3), and all controls pass, on both footings.
  **FAIL** iff `q_rho < 0.70` on either footing OR G3 fires (G12 regression). Otherwise **OPEN (partial)**, naming
  the failed gate. If G5 fails, the lane word is at best OPEN and carries "M1 only; the record's F[C,Q] is not
  solved globally (admissibility)".
- Lane words, exactly: PROVED (scope) / PROVED MODULO <named step> / OPEN (step) / REFUTED / NOT EVALUATED /
  STATEMENT FALSE. Claim closure only for the scope actually established. A negative result is a deliverable.

## 6. Scope and non-claims (frozen)

IN: the two models above on the McMillan baryons, both footings, the K_z table, the LFL1 bands, the DESI DR2 III
anchors, PSR1's measured pulsar rows, the record's 1D member control, twins/controls, grid convergence.
OUT: any change to the record's F[C,Q] or THEORY.md; any new parameter; any claim that M1 IS the nonlinear F[C,Q]
(it is N3's linearized operator, graded as stated); any claim inside 3 kpc for M2; any non-axisymmetric effect;
any re-grade of DPS1/PSR1's words; any gate word for the record; dark-matter particles; pooled footings.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
