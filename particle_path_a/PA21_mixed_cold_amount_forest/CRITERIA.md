PATH A, a quarantined lane: the no-particle rule is lifted here only (owner decision 2026-11-30). Nothing here is the framework's theory.

# PA21 criteria: the forest row for a mixed cold amount (two thirds hot fermion, one third the cold field)

Written 2026-12-08 at about 04:33 UTC (clock read first: 04:30) and committed alone, before any code of this lane.
Opened under Carl's decision 2026-12-08b and his standing instruction not to stop at NOT EVALUABLE; the other
session that carries the fail lanes asked for it after PA20. The separation of decision 2026-11-30 is kept.
kappa = 1/2 and 5.41 FITTED. Canonical / alt, never pooled. Form B, rule 6 and P9 stay adopted. A pass would not be
an adoption. **Changes no gate word. Adopts nothing.**

## 1. Question

PA20 left two cells NOT EVALUABLE because nothing on the record grades a cold amount that is part hot fermion.

**With PA20's daughters as need / 5.41 of the cold amount (0.671 canonical / 0.624 alt) and the cold field as the
rest, does the linear power the forest needs survive to z = 2 to 3, read through the record's own two forest
graders?**

## 2. What the record says, taken as given (read before this file)

- **Linear growth is Newtonian.** "a0 is absent at linear order on FRW (Q6 D0, X4)"
  (`rebuild_2026_10_22/X22_cosmic_dust_window/FROZEN_CRITERIA.md` line 7); "form B's linear content is the cold
  reference (rule 3)" (`closure_2026_11_10/FRZ1_forest_redistribution_at_z/FROZEN_CRITERIA.md` line 28). The law
  enters only the nonlinear layout. So the cold field's share grows as cold matter does.
- **Grader A, the linear proxy** (X22, `x22_cosmic_dust_window.py`, sha256 1a29c437fb72c0ff...): T^2 = (delta_m /
  delta_m of the all-cold case)^2 at its six L346 bins (z = 3 and 2) and at k5 = 4.6199 h/Mpc, read by its
  `forest_class`: FAIL if T^2(k5) < 0.9 or a bin < 0.5 or > 2.0; PASS if every bin is in [0.8, 1.2] and
  T^2(k5) >= its 5.3 keV value 0.99519; else UNDECIDED.
- **Grader B, the flux power** (SS1's `forest_eval`, `ss1_cosmo.py` c42cbad75661b847..., loaded as FRZ1 loads it;
  DESI DR1 one-dimensional flux power, 755 points, z 2.2 to 4.4, full covariance): an amplitude ratio T(k, z) on the
  pipeline's grid gives an Asimov Delta chi^2 against the cold reference (per footing: F1A's B2 cold fit); line 4.
  **Its nuisance refit** (FRZ5's `refit`, `frz5_refit.py` 8be21ba6936bc660..., reading P: per redshift bin a free
  amplitude, a tilt in [-1, 1] and a smoothing scale in [0.02, 0.30] Mpc/h, with FRZ5's frozen shift rule) gives the
  profiled Delta chi^2; line 4.
- **Known weaknesses of both** (`rebuild_2026_10_22/REQUIREMENTS_2026-11-01/FOREST_KILL_AUDIT.md`): an earlier
  kill of a 5 to 11 eV fermion used a one-dimensional proxy against an LCDM yardstick with LCDM constants and left
  out the fermion's own clustering; raw-forest chi^2 grades of the framework's own early-dust models read NOT
  DIAGNOSTIC. This lane includes the fermion's clustering, uses the per-footing fits, projects three-dimensional
  power to one dimension through the record's own pipeline, and refits the nuisances. Its reference is still the
  cold fit, not the data (Asimov).

Inputs from PA20 (`pa20_stage2.json` fabcf3a81b86b618..., `pa20.py` bac1a74a5e26005c...): per footing the share
f, 1 + z_F, x_max, and the sea's mean beta^2 function. No file is fetched. No published limit is used as a line.

## 3. The model that is graded

Three fluids in N = ln a: c (cold field plus undecayed parent), h (the fermions), b (baryons). For each:

  delta_i' = w_i + inj_i,   w_i' = -(2 + dlnH/dN) w_i + S - J_i delta_i + injw_i,
  S = (3/2) [Omega_c(a) delta_c + Omega_h(a) delta_h + Omega_b(a) delta_b],

with Omega_j(a) = omega_j a^-3 / E^2, E^2 = omega_r a^-4 + omega_m a^-3 + omega_L in units of (100 km/s/Mpc)^2,
omega_r from T_cmb 2.7255 K with 3.044 neutrino species (background only; radiation is not a source).

- **Shares.** omega_h = omega_d phi(a), omega_c = omega_d (1 - phi(a)), phi(a) = f min(1, (a / a_f)^3), a_f =
  1 / (x0 (1 + z_F)): PA20's throttled decay. Rest-mass densities only (the parent's extra rest mass and the
  daughters' kinetic energy are left out of S and E; PA20 bounds them).
- **Pressure.** J_h = (c_h k / (a H))^2, c_h = c sqrt(<beta^2>(x) / 3) over PA20's sea, x = x0 while the parent
  lasts and x0 a_f / a after; J_c = J_b = 0. When J_h > 1e4 the fermion fluid is slaved: delta_h = (3/2) (Omega_c
  delta_c + Omega_b delta_b) / (J_h - (3/2) Omega_h), w_h = 0.
- **Baryons** are held at delta_b = w_b = 0 until a = 1 / 1091, then free (QX28's treatment), in the mix and in the
  reference alike.
- **Birth, central reading INHERIT** (the lenient one for the particle): new fermions carry the cold fluid's
  contrast and flow: inj_h = (phi' / phi) (delta_c - delta_h), injw_h = (phi' / phi) (w_c - w_h), nothing on c.
  **Other bracket, SMOOTH**: fermions are born uniform: inj_h = -(phi' / phi) delta_h, injw_h = -(phi' / phi) w_h,
  inj_c = (phi' / (1 - phi)) delta_c. SMOOTH is read on grader A's bins only.
- **Start.** a_i = 2 a_H(k), a_H = 100 sqrt(omega_r) / (c k) with k in 1/Mpc: delta_c = ln(0.594 a_i / a_H), w_c = 1
  (the radiation-era log growth of a mode inside the horizon); fermions already present start on the cold fluid's
  values (INHERIT) or at zero (SMOOTH); the all-cold reference starts the same way and is the same system at f = 0.
- **Constants.** Grader A: X22's own (its OM946, OL946, h 0.674, cold amount 5.364 times the baryons), with the
  cold amount split by f. Grader B: per footing h, omega_b, omega_d of F1A's B2 cold fit, as FRZ1 loads them.
- T(k, z) = delta_m(mix) / delta_m(all cold), delta_m the mass-weighted contrast of the three fluids.

**Cases.** At the top of PA18's window, Q = 1. Central x0 = 0.5 (inside the window common to all seven clusters).
Robustness x0 = x_max and x0 = 0.1. The share f = need / 5.41 from PA20.

## 4. Words (per footing)

- **A, linear proxy:** X22's `forest_class` on the central case, INHERIT: **FOREST (LINEAR PROXY): PASS / UNDECIDED
  / FAIL**, with the worst bin and T^2(k5) at z = 3 and 2. ROBUST if x0 = x_max and 0.1 read the same word, and SMOOTH
  reads the same word; else FRAGILE (which differ).
- **A-lenient (printed beside A, no separate word):** the same started at a = 1e-3 as X22 starts, with the fermions
  smooth and the cold field untouched until then: every suppression before z = 999 is forgiven.
- **B1, flux power, Asimov:** **PASSES (Delta chi^2)** if <= 4, else **FAILS (Delta chi^2)**.
- **B2, after the nuisance refit** (FRZ5's reading P and its shift rule, its own labels): **PASSES AFTER REFIT** /
  **HOLDS ONLY WITH A PARAMETER AT ITS BOUND OR BEYOND THE FROZEN SHIFT** / **FAILS AFTER REFIT (Delta chi^2)**.
- **The lane's first line.** A FAIL and B2 FAILS AFTER REFIT on a footing: **THE MIXED COLD AMOUNT FAILS THE FOREST
  ROW ON BOTH GRADERS**. A PASS and B2 PASSES AFTER REFIT: **THE MIXED COLD AMOUNT PASSES THE FOREST ROW ON BOTH
  GRADERS** (not a candidate word: PA20's other rows stand). Anything else: **NOT DECIDED (the two graders, as
  read)**. Whatever the word, the limits of section 8 are printed beside it.

Information rows, no word:
- **I1, how much hot share the forest row takes:** f = 0.01, 0.02, 0.05, 0.1, 0.2, 0.4 and PA20's share through A,
  B1 and B2 at x0 = 0.5; the largest f on that grid, and by bisection on A alone, that reads PASS, and that does not
  read FAIL.
- **I2, PA20's tuned corner** (parent cold at recombination): x0 = 0.0203 (decay ends at 1 + z = 506) and x0 = 8.4e-4
  (ends at 21), both birth brackets, through A; INHERIT through B1 and B2.
- **I3, at recombination** (the other session's row): the fermions' Jeans length and their free-streaming horizon
  (mean speed over the sea, integrated from a_f to 1 / 1090) in comoving Mpc, the multipoles l = k D_M they
  correspond to, and the dust-like amount per baryon left on smaller scales, (1 - f) 5.41, beside the cold-sector
  requirement R1 as printed ("Dust-like from z ~ 1100 at the cosmic abundance", Omega_c / Omega_b = 5.364;
  `COLD_SECTOR_SPEC_2026-10-24.md` 330d464eb7cf795e...). Not a microwave-background computation.
- **I4, the Jeans wavenumber of the fermions** at z = 2, 2.5, 3, 10 and the redshift at which each of A's bins
  crosses it.

## 5. Controls (stage 1; all must pass before stage 2, else NOT READY and no word)

- **K0:** every pin matches; X22's `forest_class`, its bins KB346 and k5, and its T2_53 are taken from its source
  and T2_53 equals 0.99519 to 5e-6; PA20's numbers are read, not recomputed.
- **K1 (the solver against the record's):** with one cold fluid carrying X22's sound speed c_s = c_need a^(p - 1/2)
  (p = 3, its canonical c_need), its start (a = 1e-3, delta = w = a for both fluids), no radiation and baryons free
  from the start, this lane's solver reproduces X22's own `grow` at k5 and at the six bins, z = 3 and 2, to 1e-4 in
  T^2 (X22's function is called, not re-typed), and X22's printed T^2(k5) 0.998 / 0.989.
- **K2 (limits):** f = 0 gives T = 1 to 1e-8 at every k and z used; with the fermions' speed set to zero the mix
  gives T = 1 to 1e-6 (INHERIT) at x0 = 0.5; the slaving threshold 1e3 against 1e5 moves T^2 at the bins by less
  than 1e-3 relative; relative tolerance 1e-8 against 1e-10 by less than 1e-4.
- **K3 (start):** a_i = 1.5 a_H and 4 a_H, and w_c = 0 at the start, move T^2 at the bins by less than 10 % at a
  planted f = 0.5, x0 = 1 (printed; the planted case is not a graded case).
- **K4 (grader B wired as the record wires it):** the pipeline loads with the data md5
  33d7fc21bfd3d745ed71a0bbe80ca433 and 755 points; T = 1 gives Delta chi^2 = 0 and a refit <= 1e-8; FRZ1's own
  planted 3 keV thermal cut-off reproduces FRZ1's stored MUTATE Delta chi^2 on each footing to 1 %.
- **K5 (twins on A):** planted f = 0.5, x0 = 1 reads FAIL; planted f = 0.001 reads PASS.
- **MUTATE:** the fermions' pressure switched off (c_h = 0). The planted f = 0.5 twin must then read PASS and the
  stage NOT READY. Outputs under separate names.
- No number at PA20's share on any footing is printed in stage 1. One thread, niced, under 2 GB; if the pipeline
  needs more, that is a departure committed alone before stage 2.

## 6. Stages and certificate

Stage 1 (controls) is committed before stage 2. Stage 2 runs once and refuses to run again. `PA21.lean`: on integers
rounded against each claim, the words of section 4 from the graded numbers on both footings; a planted-false twin
must fail to compile. The Lean file certifies the arithmetic on computed values, not the integrations.

## 7. By-hand expectation (may be wrong)

The fermions' Jeans wavenumber at z = 3 is about 6 h/Mpc and falls as a^(1/2) going back, so A's bins at 1.1 to 3.6
h/Mpc sit inside the pressure-supported range until z of about 130 to 12. Until then only about 0.43 of the matter
clusters and it grows as a^0.6. Expected T^2 at z = 3: about 0.05 at 1.1 h/Mpc, about 0.005 at 3.6 and at k5:
**A FAIL** on both footings, ROBUST; the lenient start still FAIL. B1 in the thousands. B2 much lower than B1 (a
free amplitude and tilt absorb a great deal) and still far above 4: **FAILS AFTER REFIT**. First line expected: THE
MIXED COLD AMOUNT FAILS THE FOREST ROW ON BOTH GRADERS. The hot share the row takes: a few per cent. The far end of
the tuned corner (decay ending at z = 20): UNDECIDED or FAIL on A at k5.

## 8. Limits stated before the result

- Not blind: the expected word is stated above.
- The fermions are a fluid with a pressure term; free streaming is not followed particle by particle. Above the
  Jeans wavenumber a fluid oscillates where free-streaming particles damp, which is why the fluid is slaved there.
- Linear only. The law's nonlinear layout adds power on forest scales (FRZ1 read the full layout as a FAIL by
  excess). Whether a layout drawn on a suppressed field offsets the suppression is not graded; multiplying the two
  ratios would not be a model, and none is built here.
- Grader A's band and its 5.3 keV line are literature inputs read through LCDM (X22's own ledger says so). Grader
  B's reference is the cold fit, not the data. Neither is a fit of the mix to the forest.
- Only PA20's class: the share need / 5.41, the sea's speeds, the throttled decay. A hot share that is itself only
  part of what the clusters need is row I1.
- G11a, G13a not graded; G10c and G2 are not moved by a dark component.
