# ROF1 criteria: a smooth physical roll-off in place of rule 6's wall at R_3

Frozen before any script or number of this lane. TEST lane, not blind. Written by Claude (Opus) for the lead. Adopts
nothing: rule 6 stays ADOPTED as the owner decided on 2026-11-29; a CANDIDATE here is never a result and never replaces
the adopted rule (only the owner can). Footings canonical (a0 = 9.3603e-11 m/s^2) and alt (1.1312e-10 m/s^2), never
pooled. Kappa = 1/2 and 5.41 FITTED. Cold dark energy is a gravitating field component, never a particle. Nothing here
can say the data favour the framework.

## 0. The question (the owner, verbatim, as relayed by the lead)

"Work out what smooth physical roll-off mechanism can replace Rule 6 to hit ~0.49 of the bare law in early-type KiDS
outer halos while keeping SPARC discs and the Milky Way inside 82 kpc at 1.0."

## 1. What I had seen before freezing (house rule: say it)

The lead's brief (targets, gates G1-G5, suggested keys K1-K5, method). Read in this session: the handoff
`CLAUDE_HANDOFF_RULE6_2026-11-29.md`; RGK1's `RESULT.md`, `rgk1_layout.py`, `rgk1_layout_eval.py`, `rgk1_ko2B.py` and
the numbers in `rgk1_ko2B_A_c.json` / `.out` (layout A: primary noiseless R_ext late 0.1402 / 0.1396, early 0.1388 /
0.1387; data late 0.277 +- 0.176 (jk), early 0.487 +- 0.050 (jk); s_tot = sqrt(s_jk^2 + 0.05^2) = 0.183 / 0.071);
the prefix of XJ1's `xj1_lens3.py` (halo, profile_E, surf_kpc and the shell columns R_fold = R_1, R_2, R_3, R_ta);
one shell file (log M_b 10.9 canonical: R_1 196.9, R_2 134.3, R_3 105.4, R_ta 378.4 kpc at z 0); `xj1_contain.py`
and its SPARC containment (0 of 175 galaxies beyond R_3; worst 0.767 at mass-to-light 0.5); RSC1's RESULT (rows,
classes, Milky Way R_3 99.5 / 99.4 kpc); XJ1 RESULT's forest table (Delta chi^2 by settled radius: 0.5 R_fold 0.583 /
0.794, R_3 0.512 / 0.691, R_2 1.213 / 1.648, 0.75 R_fold 1.909 / 2.584, R_fold 3.938 / 5.366); CSD1 RESULT section 1-2
(supply 1-7 % S-seed, 2-12 % S-cos of the law's charge at the caustics); the open puzzle 3.4 and 3.10; RGK1's frozen
words for row 12. No number of any roll-off exists anywhere I have read.

## 2. Inputs (read-only; no other lane's file is edited)

- Layout A and the KO2 chain: `closure_2026_11_29/RGK1_kids_stack_rows_adopted_rule/rgk1_ko2B.py` (copied into this
  folder as `rof1_ko2.py` with the changes of section 5 only), `rgk1_layout.py` (copied as `rof1_layout.py`),
  `rgk1_layout_eval.py` (imported read-only), KO2's cache as rebuilt by RGK1 (read-only, outside the repo), KO2's
  `ko2.json` (KA-B5).
- XJ1: `closure_2026_11_14/XJ1_exact_junction_zero_velocity_surface/xj1_lens3.py` prefix (executed read-only as RGK1
  does), its `shells/` (R_1 = R_fold, R_2, R_3, R_ta columns), `xj1_contain.py` logic (copied) and `xj1_contain.json`.
- JNT2's boundary `closure_2026_11_13/JNT2_crossing_speed_joint/jnt2_common.py` (v_L, v*(z)), as RGK1 uses it.
- SPARC: QX8's loader `closure_2026_11_06/QX8_sparc_exact_field/qx8.py` (as xj1_contain.py loads it).
- Record lines quoted, not recomputed: SPARC law-only rms 0.0560 / 0.0558 (DTR1 KA2, XJ1); the forest table above;
  CSD1's supply; NOGO1's 59.49 / 59.50 M_b per kept baryon.

## 3. The roll-off family (one construction, keys K1-K3)

For a system below v*(z) with settled radius x_3 = R_3 / r_M < x_ta (r_M = sqrt(G M_b / a0); X, x_s, x_ta, C_R as in
XJ1's halo / profile_E), a weight S(x) in [0, 1] with S = 1 for x <= x_3, continuous and non-increasing beyond:

- law part: D(x) = integral_0^x S(u) dM_ph(u), stopped where D reaches X;
- reference part: E(x) = t' integral_0^x (1 - S(u)) dC_R(u), with t' = (X - D(x_ta)) / integral_0^{x_ta} (1 - S) dC_R
  (t' = 0 if D(x_ta) >= X);
- cold mass M_S(x) = D(min(x, x_ta)) + E(min(x, x_ta)); so M_S(x_ta) = X (the share at turnaround kept, as layout A).

With S the step at x_3 this is layout A exactly (D = C_in, t' = t). With S = 1 everywhere it is the capped law
min(M_ph, X) out to x_ta. Inside R_3, M_S = M_ph identically for every S of the family (the theorem behind G2).
Systems above v*(z) keep the reference layout (no KiDS lens or pool object is above it, RGK1). Mode 2 nodes
(x_3 >= x_ta) keep layout A's form unchanged.

- **K1, radius in units of R_3.** S = exp(-ln^2(x / x_3) / (2 w^2)) for x > x_3; w in ln r. Physical reading: the
  stream-mixing region does not end at a surface; the law's phantom fades over a fixed logarithmic distance beyond
  the third caustic. Grid w = 0.25, 0.5, 1.0, 2.0, plus the limits w -> 0 (layout A) and w -> infinity (capped law).
- **K2, the continuous caustic (stream-crossing) count.** n(x) piecewise linear in ln x through (x_3, 3), (x_2, 2),
  (x_1, 1), (x_zv, 0) (FLD1 / XJ1 shell columns R_3, R_2, R_1 = R_fold, R_ta at the system's M_b and z), extended
  beyond x_zv with the last segment's slope; S = exp(-(3 - n)^2 / (2 w^2)) for n < 3; w in caustic-count units.
  Physical reading: rule 6 counts shell crossings; this makes the count continuous. Grid w = 0.5, 1.0, 2.0.
- **K3, the system's speed against v*(z).** The system carries layout A with weight sigma = 1 / (1 + exp(ln(v_L / v*)
  / w)) and the reference layout with 1 - sigma (the smooth version of rule 6's speed cut). Grid w = 0.3 and
  w -> infinity (sigma = 1/2). It is applied at every radius, so it also changes the halo inside R_3.
- **Not frozen: K4** (phase-space density or dynamical age): the KO2 chain carries no per-galaxy variable of this kind
  other than the colour type, and keying on type is the per-class switch the brief excludes. **K5** (external field /
  tide): not built in KO2's chain (would need each lens's environment field); not evaluated here.

**What separates early-type outer halos from SPARC discs and late types at the same r, per key (stated before any
number).** K1, K2 and K3 are functions of (r, M_b, z) only. None of them separates an early-type halo from a late-type
halo of the same M_b and z. Early and late KiDS stacks differ only through their mass and redshift distributions
(mass-half thresholds late 10.49, early 10.73). So a key that lifts the early types lifts the late types by nearly the
same amount. SPARC discs and the Milky Way are separated from the KiDS outer halos by radius alone: every SPARC point
and the Milky Way to 82 kpc lie inside R_3 (XJ1, RSC1), so K1 and K2 leave them at the law by construction. K3 has
no such protection: for systems near v* it moves the halo inside R_3.

A width that is chosen to hit 0.49 is a FIT, a new fitted constant, and is reported as one.

## 4. Gates

- **G1 (KiDS early types, RGK1's readout through its code path).** Row 12 primary design, early types, noiseless
  recovered R_ext of the key (KO2's pool, designs, normal matrix and jackknife unchanged); hit if
  |R_key - 0.487| <= 0.071 (s_tot of the data reading, RGK1 / KO2), on each footing. The fitted width w* is found by
  interpolating R_early(w) over the grid (linear in ln w) on each footing, then a confirmation run at w* is graded.
  If the reachable range over the grid and both limits (w -> 0, w -> infinity) does not meet [0.416, 0.558], the key
  CANNOT REACH 0.49.
- **G2 (SPARC discs and the Milky Way to 82 kpc).** (a) SPARC: max |delta log g| <= 0.01 dex over every point of the
  175 galaxies at mass-to-light 0.5, 0.3 and 0.8, delta log g = log10[(1 + M_key(r)) / (1 + M_ph(r))] with the
  galaxy's M_b as xj1_contain.py takes it and z = 0 (point-mass baryons, as XJ1 / RSC1). The rms 0.0560 / 0.0558 is
  unchanged (|change| <= 0.001) if every point has delta = 0; otherwise this lane does not recompute it and G2 fails.
  (b) Milky Way (log M_b 10.825, z 0): max |delta log g| <= 0.01 dex on 1 to 82 kpc; reported also at M_b -0.2 dex.
- **G3 (other rows keep their reading).** (i) Row 12 late types, primary: RGK1's word LAYOUT CONSISTENT (|d| <= 2,
  d = (0.277 - R_key) / 0.183) must hold; the untied B3 design and the secondary design reported for both types, with
  RGK1's FRAGILE flag status and the NOT SEPARATED FROM THE LAW flag (|R_key - 1| < 2 s_tot). (ii) Rows with tested
  radii beyond R_3 that RSC1 lists for the Milky Way and its hosts (30 beyond 100 kpc, 34 to 120 kpc, 35-37 hosts at
  116-165 kpc): the enclosed-mass change of the key against layout A at the Milky Way mass at 100, 120, 150, 165, 200
  and 250 kpc; KEPT (BOUNDED) if <= 0.02 dex (RSC1's line) at every radius, or, for row 30, if the key's mass lies
  between layout A and the law at every radius (the record holds both readings, +1.40 / +1.39 canonical and
  +1.47 / +1.57 alt, field stars); otherwise CHANGE NOT GRADED. (iii) Rows 11, 13, 21, 22, 24, 25, 39, 40, 41 need
  their own chains (XJ1 lens3, ONE1, the forest, WLJ2, the Euclid gates); this lane does not re-run them and lists
  them as OPEN.
- **G4 (forest).** XJ1's forest chain is a multi-hour, multi-seed run: NOT EVALUABLE here. Scaling argument reported:
  the equivalent sharp settled radius f_eq (in R_fold) that holds the same law-form charge, M_ph(x_eq) = D(x_ta), at
  forest halos log M_b 8, 9, 10 at z 2.2, 3.0, 4.4, placed against XJ1's table (Delta chi^2 = 4 between 0.75 and 1.0
  R_fold canonical, between 0.75 and 1.0 alt, by linear interpolation in f). Said as LIKELY HOLDS / LIKELY FAILS, never
  a grade.
- **G5 (charge).** Total cold mass at r_ta equals X (<= 59.49 / 59.50 M_b) by construction; checked. Reported: the
  law-form charge the key needs, D(x_ta) / C_law(R_3), at the Milky Way and at log M_b 10.8, z 0.25, against CSD1's
  delivery of 1-12 % of C_law(R_3) (already short for layout A).

## 5. Changes to the copied scripts (nothing else)

`rof1_layout.py`: RGK1's builder plus, per node, x_1, x_2, x_zv (shell columns 5, 6, 3) and v_L / v*. `--mutate`
(MT2) puts R_1 in place of R_3 and must fail KA-L1. `rof1_ko2.py`: RGK1's copy of KO2's form-B script, with several
layouts (A and roll-off members) evaluated in one run that shares the pair lists; each layout's own cells, node
tables, centre points and fits as RGK1 builds them for layout A; outputs per layout. No pool, reach, window, design,
shuffle or grading change.

## 6. Words

Per key per footing: **HITS ALL** (G1, G2, G3 (i)-(ii) pass and G3 (iii) re-run: not possible in this lane) /
**HITS G1 AND G2, G3 OPEN** (rows named) / **HITS G1, BREAKS** (which gate) / **CANNOT REACH 0.49** /
**NOT EVALUABLE**. Every hit carries "CANDIDATE, FITTED WIDTH w* = ...". Lane word: **ONE KEY HITS (CANDIDATE, FITTED
WIDTH)** / **TWO KEYS HIT (...)** / **NO SMOOTH KEY** / **NOT EVALUABLE**, said with G3 OPEN where it applies.

## 7. Known answers (a failure stops the label)

- KA-L1: Milky Way R_3 99.5 +- 1 kpc, R_fold 186 +- 1 (RGK1's).
- KA-W0: the roll-off construction at w = 1e-6 (K1) equals layout A's E.M3 to 1e-6 (relative) at 50 radii per node at
  every node; the A layout through this lane's copy reproduces RGK1's `rgk1_ko2B_A_c.json` R values (primary,
  secondary, untied; late and early; noiseless) to 1e-6: 0.1402 / 0.1388 canonical, 0.1396 / 0.1387 alt.
- KA-WINF: S = 1 gives min(M_ph, X) to x_ta to 1e-6; KO2's KA-B4 (the law planted everywhere returns R = 1) passes:
  the bare law's 1.0.
- KA-Q: M_S(x_ta) = X to 1e-6 at every node and member.
- KA-SP: the recomputed SPARC containment equals `xj1_contain.json`'s worst R_3 ratios to 1e-9.
- RGK1's KA-B1, KA-B1b, KA-B2a, KA-K2a, KA-K3, KA-B5 on every run; KA-N on the layouts of the confirmation run.
- Lean: monotonicity of S, S = 1 inside x_3 (so M_S = M_ph there), the w -> 0 limit of the K1 weight for x > x_3,
  and the charge identity D + E = X at x_ta; with a MUTATE file that fails.

## 8. Wrong twins (must bite)

- MT1, inverted step: S_inv = 0 inside x_3 (reference layout inside R_3), rising as 1 - K1's weight beyond. It must
  break G2 (SPARC max |delta log g| > 0.01).
- MT2, R_1 in place of R_3: the layout builder must fail KA-L1 and print no word.

## 9. Priors (before any number)

- K1 reaches [0.416, 0.558] on the early types: 65 %. Given a hit, late types stay LAYOUT CONSISTENT: 75 %. G2 holds:
  97 % (by construction). Forest scaling LIKELY HOLDS at w*: 45 %. G5: the key needs more law-form charge than layout
  A: 95 %.
- K2 behaves like K1 (same word): 80 %.
- K3 CANNOT REACH 0.49: 95 %; it breaks G2 for SPARC discs near v*: 40 %.
- Lane word ONE or TWO KEYS HIT with G3 OPEN: 55 %; NO SMOOTH KEY: 40 %.

## 10. Compute

At most 2 processes, one thread each, nice 10; no pgrep loops. POST HOC items (any key or width thought of after
numbers) go to AMENDMENTS.md and cannot earn a hit word.

Kappa = 1/2 and 5.41 FITTED. Rule 6 stays ADOPTED. Adopts nothing.
