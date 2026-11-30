PATH A, a quarantined lane: the no-particle rule is lifted here only (owner decision 2026-11-30). Nothing here is the framework's theory.

**New constants: the dark medium's particle mass m, and the heating efficiency f_h (T_medium = f_h m sigma^2; frozen at 1, and degenerate with m, because only m f_h^(3/8) enters). Inherited from QX28, not new: K_min (1.585e-6 / 1.0e-6), R = 5.562, and the law at a0 on each footing.**

# PA2 result: NO SINGLE MASS on either footing. A local T < T_c(rho) rule cannot pass the ellipticals, X-COP and groups together

Criteria: `CRITERIA.md`, sha256 c4d8a3ff...a3287cb, frozen 2026-11-30T02:01:31Z, committed alone (5a9100602a). Both
footings, never pooled. kappa = 1/2 and 5.41 FITTED. A pass is not an adoption. Adopts nothing. Inside Path A the
5.41 x baryon component is called the dark medium.

## 1. Words per part per footing

| part | canonical | alt | the line, in one phrase |
|---|---|---|---|
| **P1** one m for G3 + G4 + G5 | **FAILS** | **FAILS** | No m interval passes all three. G4 (X-COP) passes at no m at all. G3 passes only for m in [5.25, 5.56) / [5.36, 5.76) eV, and G5 only for m < 3.42 / 3.42 eV. No pair of the three gates passes together |
| **P2a** SPARC fully condensed + G1 | **NOT EVALUABLE** (no P1 layout) | **NOT EVALUABLE** (no P1 layout) | Diagnostic layout (the m interval with the fewest failed P1 gates, about 2.0 / 2.7 eV): every one of the 3,391 SPARC points is condensed and G1 is 0.0591 @ 0.58 / 0.0621 @ 0.51. That would pass |
| **P2b** KiDS C2 + dSphs | **NOT EVALUABLE** (no P1 layout) | **NOT EVALUABLE** (no P1 layout) | C2 is +0.685 / +0.718 at every m <= 3 eV, against \|C2\| <= 0.05. 40 / 41 of the 59 lens points lie beyond the TF radius, where there is no condensate, so they are normal at every m. The dSphs pass (G7 0.0000) |
| **P3a** shock reachability | **PASSES, with the choice Q_prim** | **PASSES, with the choice Q_prim** | n lambda^3 falls as entropy rises, and rho/sigma^3 is invariant under adiabatic expansion (Lean). A medium condensed early stays condensed at the cosmic mean and goes normal where heating drops rho/sigma^3 below threshold. The choice is the primordial entropy: Q_prim >= 5.95e-36 / 6.64e-36 kg s^3 m^-6 |
| **P3b** dust-like early (G6a) | **FAILS** | **FAILS** | The galaxies' condensed EOS P = K_min rho^3 at the cosmic mean gives a comoving Jeans length of 4.31 / 1.1e3 / 4.21e5 Mpc (canonical) and 3.42 / 874 / 3.34e5 Mpc (alt) at z = 10 / 100 / 1089, against 0.646 |
| **P4** rule 6 / rule 5 (reported) | see section 5 | see section 5 | The X-COP layout is a condensed core and a normal envelope in hosts faster than v*. Rule 6 keeps such hosts on the reference layout at every radius, so this is not rule 6. Groups slower than v* have normal outer points that straddle R_3 (scaled). The normal phase's 5.562 M_b is QX28's, by construction |

**Lane word: NO SINGLE MASS / NO SINGLE MASS** (canonical / alt). Reading this beside P2 and P3:
- P2b (KiDS) fails at every m under the frozen reading, so "that layout" could not have passed P2 even if P1 had a
  window.
- P3b fails on the condensed EOS the galaxies need.

## 2. The model as run

- **The phases are QX28's own, imported read-only** (`qx28.py`; QX28's folder is not edited):
  - condensed: the law on baryons plus the TF condensate (P = K_min rho^3, total R M_b);
  - normal: Newtonian, (1 + R) M_b tracing the baryons.
- **The rule.** Condensed at r iff f_h m sigma(r)^2 < k_B T_c(rho(r)) for an ideal Bose gas. In the equivalent form
  (Lean), condensed iff m < m_*(r), where m_*^4 = (2 pi)^(3/2) hbar^3 rho / (zeta(3/2) f_h^(3/2) sigma^3).
- **Frozen reading A:**
  - rho = the TF condensate's own density at r;
  - sigma^2 = V_c^2 / 2 of the condensed state;
  - each graded point is predicted with its own phase's formula.
- **The layout is piecewise constant in m**, so P1 is an exact scan over every interval between the sorted critical
  masses of the 136 hot-side points, plus a log grid from 1e-4 to 1e4 eV.

## 3. Numbers (pa2.py; 16.8 s, about 100 MB)

| quantity | canonical | alt |
|---|---|---|
| m_* (eV), ellipticals [min, median, max] | [5.09, 5.49, 6.97] | [5.36, 5.75, 7.27] |
| m_*, X-COP (points with no condensate) | [0, 2.04, 4.51] (12 / 35) | [0, 1.97, 4.50] (14 / 35) |
| m_*, groups (no condensate) | [0, 0.93, 4.69] (40 / 80) | [0, 0, 4.60] (42 / 80) |
| m_*, SPARC (3,391 points) min / median | 4.75 / 8.96 | 4.73 / 9.28 |
| m_*, KiDS lenses (no condensate) | max 9.05 (40 / 59) | max 9.30 (41 / 59) |
| m_*, dSphs | [18.7, 29.3] | [19.2, 30.0] |
| m range where G3 passes alone | [5.252, 5.556) | [5.356, 5.762) |
| m range where G5 passes alone | [0.0092, 3.423) | [0.0186, 3.423) |
| m range where G4 passes alone | none | none |
| best interval (fewest fails), m | [1.997, 2.041): G3 +0.203 F, X-COP +0.012 / 0.151 F, groups [-0.065, +0.180] P | [2.682, 2.695): G3 +0.181 F, X-COP +0.072 / 0.126 F, groups [-0.046, +0.222] P |
| m <= 1 eV (all that can condense is condensed) | G3 +0.203, X-COP -0.058 / 0.214, groups [-0.065, +0.168] | G3 +0.181, X-COP -0.080 / 0.218, groups [-0.102, +0.166] |
| m >= 10 eV (hot side all normal) | G3 -0.401, X-COP +0.120 / 0.139, groups [+0.129, +0.430] | same |
| P2 at the best interval: SPARC normal points; G1; C2; G7 | 0 / 3391; 0.0591 @ 0.58; +0.685; 0.0000 | 0 / 3391; 0.0621 @ 0.51; +0.718; 0.0000 |
| P3: Q_m at the best m (kg s^3 m^-6); largest Q among condensed points | 2.37e-41; 5.95e-36 | 7.46e-41; 6.64e-36 |
| P3: sigma_cosmic allowed at z = 1089, condensed / Liouville (km/s) | < 4.97e4 / <= 788 | < 3.39e4 / <= 760 |
| P3b: lambda_J with K_min, z = 10 / 100 / 1089 (Mpc; line 0.646) | 4.31 / 1.1e3 / 4.21e5 | 3.42 / 874 / 3.34e5 |

Readings B (rho = R rho_b) and V (the host's virial sigma) are reported only. Neither has a window. G3 alone passes at
[8.0, 15.4) / [7.0, 15.0) eV in B and [6.2, 6.8) / [6.3, 7.0) eV in V. G5 alone passes below 2.9 / 2.7 eV in B and
below 4.0 / 4.1 eV in V. G4 passes nowhere.

## 4. Known answers and twins

- **Known answers, all PASS:**
  - KA1: QX28's host threshold put back into the per-point machinery reproduces QXA1's numbers to 4.9e-5. These are
    G3 -0.1614 / -0.1721, X-COP +0.1204 / 0.1393, groups [+0.1292, +0.4303] and C2 -0.0490 / -0.0486. It also
    reproduces G1 0.0591 @ 0.58 / 0.0621 @ 0.51.
  - KA2: with every point condensed (T_c -> infinity), the per-point machinery reproduces QX28's M1. That is
    G3 +0.2031 / +0.1807, X-COP -0.2067 / 0.2897 and -0.2640 / 0.3202, and groups [-0.188, +0.006] /
    [-0.235, -0.038], which PASS.
  - KA3: QX28's own `grade()`, run through a `Phase` subclass that carries the local rule, agrees with the per-point
    aggregation to 4.4e-16 / 2.8e-16.
  - KA4: the helium-4 ideal-gas T_c is 3.134 K, and n lambda^3 = zeta(3/2) at T_c to 4e-15.
  - KA5: with every point normal, the machinery reproduces QX28's M2: G3 -0.4014, C2 +0.761 / +0.801, G1 rms
    0.3605 / 0.3599.
  - KA6: QX28's G6a lambda_J is reproduced.
- **Twins, all BITE:**
  - MT1 (T_c ~ rho^-2/3): helium T_c 1.2e-38 K, and 78 / 60 hot-side points change phase. It also has no window.
  - MT2 (T ~ a^-1): rho/sigma^3 changes by a factor of 3.6e4 between z = 1089 and today.
  - MT3 (no heating, so every point is condensed): fails G3 and G4.
- **Lean.** PA2.lean has 10 theorems: exit 0, no sorry; the only message is a deprecation warning for `push_neg`
  (compile.txt). PA2_MUTATE.lean has 10 false variants: exit 1, with 15 errors and at least one inside each theorem
  (compile_MUTATE.txt). The certificate covers the algebra only.

## 5. P4, reported: does the layout look like rules 5 and 6?

Read at the diagnostic m (2.02 / 2.69 eV). The R_3 values below are 99 kpc at log M_b 10.825, scaled as r_ta. That
scaling is a stated assumption, not the record's construction.

- **Ellipticals** (V_f 165-267 km/s, slower than v*): all graded points (2-8 Re, out to 35 kpc) are condensed. That
  is inside R_3, so it looks like rule 6 ("the law inside R_3").
- **X-COP** (V_f 1056-1387 km/s, faster than v* = 668.5 / 807.9):
  - every host has a condensed core and a normal envelope: 2-3 of 5 points condensed canonical, 1-2 alt;
  - the last condensed radius is 274-407 / 136-250 kpc, inside R_TF of 537-716 kpc.
  - Rule 6 keeps a host faster than v* on the reference layout at every radius, so this does **not** look like rule 6.
- **Groups** (V_f 360-645 km/s, slower than v*):
  - the inner point is condensed and the outer point normal: 19 of 20 groups canonical, 14 of 20 alt; the rest are
    all normal;
  - the condensed points sit at 155-309 kpc, and the normal points at 357-797 kpc canonical and 253-797 kpc alt.
    The normal points straddle R_3 (scaled, 270-551 kpc). This radius check was run after the main run, in a
    one-line read of pa2.py's build(); it is reported, not graded.
  - Where a normal point falls inside R_3, rule 6 would put it on the law, so this does **not** fully look like
    rule 6.
- **Rule 5:** the normal phase holds R = 5.562 x the baryons inside r. That is QX28's construction, close to rule 5's
  5.41 by input and not derived. The hot systems are not wholly normal in this layout.
- **The phase boundary follows phase-space density rho/sigma^3, not speed.** It cuts through hosts on both sides of
  v*.

## 6. Said plainly

A local rule of the form "condensed where the dark medium is colder than its own condensation temperature" is a
cut in phase-space density, rho/sigma^3. One mass sets the cut. The dense, cold ellipticals have the highest
critical masses on the hot side (5.1-7.3 eV), and the hotter, more diffuse groups the lowest (below 4.7 eV, with half
their points holding no condensate at all).

The ellipticals need their heaviest members partly normal. That happens only for m of about 5.3-5.8 eV. At that mass
every group and every X-COP point is already normal, and the groups fail as QX28's did. The groups need to be
condensed, which takes m below 3.4 eV, and then every elliptical is condensed and keeps the law's deficit
(+0.20 / +0.18). So the ellipticals and the groups want the cut on opposite sides of each other.

X-COP cannot be fitted by any m. Condensed cores in normal envelopes bring the mean to +0.01 / +0.07, but the rms
stays at 0.13-0.15 against 0.10. The profile shape is wrong, as QXA1 found for the all-condensed case.

Two further walls stand whatever m is:
- **KiDS.** Under this reading there is no condensate beyond the TF radius (57-173 kpc for galaxies), so two thirds
  of the KiDS lens radii are normal at every m and the lensing shift is +0.69 / +0.72.
- **The early universe.** In the reverse order the cold early medium is condensed. With the stiffness the galaxy
  cores need, it is a stiff fluid at the cosmic mean (QX28's G6a, unchanged). The entropy bookkeeping of the reverse
  order itself is fine: shocks lower rho/sigma^3, and expansion leaves it alone.

This lane does not reproduce rule 6. Its boundary sits inside clusters faster than v*, and inside groups slower than
v*, at radii that straddle R_3.

## 7. Limits

- **The pointwise reading of a mixed host.** Each point uses its own phase's QX28 formula, with the full-host TF
  mass. No self-consistent two-phase hydrostatic solution is built, and no condensate-normal interface or phonon
  force across it.
- **The thermodynamics.** The medium is an ideal Bose gas; interactions shift T_c by O(1). T_medium = m sigma^2,
  with sigma from the condensed state's V_c / sqrt 2: an isothermal estimate, with no shock-jump conditions. f_h is
  degenerate with m, so an O(1) heating efficiency moves the m scale by f_h^(-3/8) and does not change any word.
- **Inputs not re-solved.** K_min and R are QX28's, and K_min was not re-calibrated under the local rule. Readings B
  and V are reported only.
- **Data.** X-COP masses are hydrostatic and the group masses provisional (UA1), as in QXA1. No LCDM-processed number
  is used as data.
- **P4's R_3** is a scaling of one record example, not FLD1's shells.

## 8. The next gates (not graded here)

| gate | what would decide it |
|---|---|
| a self-consistent core / envelope host | Solve TF in the core plus a normal envelope with matched pressure, the phase decided self-consistently, on the 7 X-COP hosts. Does any interface fix the X-COP rms (0.13-0.15 against 0.10)? |
| KiDS beyond R_TF | A condensate halo that reaches 1 Mpc, which needs a softer EOS or a normal-phase phonon force. The C1 / C2 calibration would then be redone |
| a two-EOS medium | The galaxies' K_min in cores and a dust-like EOS at the cosmic mean (PA1's k(h); W1 wall) |
| a rule not in rho/sigma^3 | The ellipticals-groups ordering is the obstacle. Any thermodynamic rule that is monotone in phase-space density inherits it |

## 9. Files

All in `particle_path_a/PA2_local_phase_rule/`:
- the criteria: CRITERIA.md, CRITERIA_SHA256.txt;
- the main run: pa2.py, pa2.out, pa2.json, run_time.txt (run_main.log is git-ignored and identical to pa2.out);
- the POST HOC run: pa2_posthoc.py, pa2_posthoc.out, pa2_posthoc.json (AMENDMENTS.md A1);
- the Lean certificate and its twin: PA2.lean, PA2_MUTATE.lean, compile.txt, compile_MUTATE.txt;
- run_commands.txt, AMENDMENTS.md and this file.

The JSON files carry the banner as their first key.

kappa = 1/2 and 5.41 FITTED. Not theory closed. A Path A result, not the framework's. Adopts nothing.
