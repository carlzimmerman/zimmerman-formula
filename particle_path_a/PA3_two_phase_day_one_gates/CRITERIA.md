PATH A, a quarantined lane: the no-particle rule is lifted here only (owner decision 2026-11-30). Nothing here is the framework's theory.

# PA3 criteria: two-phase dark medium, day-one gates for a CLASS of phase rules

Frozen before any PA3 script or number. Lane id PA3, folder `particle_path_a/PA3_two_phase_day_one_gates/`. Written
2026-12-06 about 18:40 UTC on local main at b9305d530d. kappa = 1/2 and 5.41 FITTED. Footings canonical
a0 = 9.3603e-11 and alt a0 = 1.1312e-10 m/s^2, graded separately, never pooled. POST HOC throughout: every data set
here was seen by earlier lanes (QX28, QXA1, PA2), so every word below is information only and no gate word of the
framework changes. A pass here is not an adoption. Adopts nothing. Inside this folder the 5.41 x baryon component is
called the dark medium.

## 0. The owner's words (verbatim) and the condition they set

Recorded in `closure_2026_12_06/OWNER_DECISION_2026-12-06b_PARTICLE_RULE_AND_UNLIKE_BARYONS.md` (2026-12-06, about
18:34 UTC), in answer to a pasted third-party text asking whether to drop the "never a particle" rule to put a
two-phase superfluid condensate through day-one tests against G0, G4, G10, G11 and G13:

> "you can drop never a particle if you need to.."

> "but it must be unlike barynoic matter"

Binding reading (that file's section "How the coordinating session applies it"): the dark medium is not made of
standard-model baryons and is not counted in the baryon density; it carries no electromagnetic or strong interaction;
it is not a mirror copy of ordinary matter (no dark atoms, no dark chemistry, no radiative cooling into discs). A
candidate that needs any of these reads FAILS THE OWNER'S CONDITION (P4).

## 1. What was seen before this file (priors)

- Read in full: `particle_path_a/README.md`; PA2's RESULT.md (every number in it); PA2's `pa2.py`; the head of PA2's
  CRITERIA.md (sections 0-1); PA2's run_commands.txt, run_time.txt and the head of PA2.lean; the owner decision above.
- Read in part: GTL1 LEDGER rows G0, G0a, G0b, G10-G13 (`closure_2026_12_04/GTL1_gate_table_in_lean/LEDGER.md` lines
  28-87); `closure_2026_12_05/RTS1_relativistic_theory_specification/FORM_B_RELATIVISTIC_THEORY.md` lines matching
  "v*" (v*(0) = 668.5 / 807.9 km/s); the headlines of `particle_path_b2/UQ1_*` and `UQ2_*` RESULT.md (B2 EXCLUDED AS
  THE COLD COMPONENT); the first 30 lines of `closure_2026_12_02/CODEX_rule6_dynamics/wave_clock/cold_fold/RESULT.md`.
- Numbers known before this file (PA2's, not computed here): PA2's per-gate m windows (G3 [5.252, 5.556) /
  [5.356, 5.762) eV; G5 [0.0092, 3.423) / [0.0186, 3.423); G4 none); its best interval and all-condensed /
  all-normal rows; its critical-mass ranges per class (ellipticals highest on the hot side, groups lowest, 40 / 80
  and 42 / 80 group points with no condensate; 40 / 59 and 41 / 59 KiDS points with no condensate); P3b lambda_J
  4.21e5 / 3.34e5 Mpc at z 1089 against 0.646.
- No PA3 number (no layout under any (C, n) or g_c, no held-out split) has been computed or looked at.
- Sketched by hand before this file: (a) PA2's rule T < T_c(rho) with T = f_h m sigma^2 is, at fixed m, the cut
  rho / sigma^3 > Q_m, Q_m = zeta(3/2) f_h^(3/2) m^4 / ((2 pi)^(3/2) hbar^3) (PA2's `Qm_SI`); so it is the n = 3
  member of family D below, with C = Q_m. (b) In family A, g_N,all = (1 + R) g_N,b pointwise in the frozen reading
  below, so a cut on all matter equals a cut on baryons alone at g_c / (1 + R): the layouts are identical. (c) For any
  n > 0, a medium that is cold at the cosmic mean (sigma -> 0) sits above every boundary rho = C sigma^n, i.e.
  condensed early; with the galaxies' stiff condensed EOS that is PA2's P3b wall.
- Prior (stated so a reader can discount it): I expect NO RULE IN THIS FAMILY SORTS THEM. X-COP passed under no
  layout PA2 or QXA1 tried (all-condensed, all-normal, core / envelope); I expect it to be the wall for every family.
  I expect n < 0 (condensed where hotter) may give PASSES TWO (ellipticals + groups), and family A to fail X-COP.

## 2. Machinery (reused, not rebuilt)

- `pa2_lib.py` = a byte-identical copy of PA2's `pa2.py` (git blob 233562a07fe766ce3a53cab3a3108507bdfb2fd3, which
  already carries the banner). It imports QX28 (`closure_2026_11_06/QX28_superfluid_two_phase/qx28.py`, blob
  3ba69958fb1da209a13d61cfe1385dbd66b092d8) read-only, PA2's way. PA1, PA2 and QX28 are not edited. `pa3.py` imports
  `pa2_lib` and uses its `build(f)`, `sparc_build(f)`, `gates()`, `g1()`, `lamJ()`, `cs_K()`, `Qm_SI()`, `mstar_eV()`.
- Phases: QX28's (condensed: the law on baryons plus the TF condensate P = K_min rho^3 of total mass R M_b; normal:
  Newtonian, (1 + R) M_b traced on the baryons; R = 5.562). Each graded point is predicted with its own phase's
  formula (PA2's pointwise reading).
- Hot-system gates, with PA2's graders and marks (called here H3, H4, H5 to keep them apart from the framework's gate
  ids; PA2 called them G3, G4, G5): H3 ellipticals |mean| <= 0.15 dex (21 points, 7 hosts); H4 X-COP |mean| <= 0.05
  and rms <= 0.10 (35 points, 7 hosts); H5 groups: the bracket [f_* = 1, f_* = 0] contains [-0.05, +0.05] overlap
  (PA2's rule: lo <= 0.05 and hi >= -0.05; 80 points, 20 groups x 2 stellar fractions).
- Cold systems (P2): SPARC G1 (PA2's `g1`: rms and median U, Q8's line); dSph G7 (median shift <= 0.05); KiDS C2
  (|C2| <= 0.05, C2 = mean d of the 59 lens points minus QX28's base, PA2's line).

## 3. P1, the phase-rule families (graded per footing)

- **Family D (density-dispersion), constants (C, n).** Condensed at a point iff rho > C sigma^n, i.e. iff
  q_n = ln rho - n ln sigma > ln C. Frozen reading A (PA2's): rho = the TF condensate's own density at the point,
  sigma = PA2's sigma (V_c / sqrt 2 of the condensed state). A point with rho = 0 (beyond R_TF) is normal at every C.
  n grid: -4 to 12 in steps of 0.25, plus 15, 20, 30, 50, 100. At each n, the layout is piecewise constant in ln C,
  so the scan is exact: every interval between the sorted q_n of the 136 hot points (rho > 0), plus one interval
  below all and one above all (PA2's `scan` edges). Reading B (rho = R rho_b) is reported, not graded.
- **Large-n limit (n = infinity), graded as its own row:** condensed iff rho > 0 and sigma < sigma_c; exact scan over
  sigma_c.
- **Family A (acceleration), one constant g_c.** Condensed iff g_N,all < g_c, g_N,all = G (1 + R) M_b(<x) / x^2
  (baryons plus the medium in the normal phase's tracing; phase-independent, so no self-consistency loop). Every point
  is eligible (no rho requirement). Exact scan over the sorted g_N,all of the hot points. For KiDS points (P2) M_b(<x)
  is the lens's total M_b (PA2's point-mass radius); for SPARC points it is QX28's `expdisc(M_b, 3.2 R_d)(x)`.
- **Word per family and footing:** PASSES ALL THREE (give the region: the n values and ln C intervals, or the g_c
  interval) / PASSES TWO (which pair; some constants pass that pair together) / FAILS (at no constants do two pass
  together). Family D's word is over all its n (including the n = infinity row); the n < 0 part is reported apart.
- **Best-failing constants** (when nothing passes all three): fewest failing gates, then the smallest largest
  violation (PA2's `viol`, in dex), PA2's rule.

## 4. Held-out guard (frozen; used only if a region passes all three on the full sample)

- Split by host: key = "EL<i>" for ellipticals, the X-COP cluster name, "GR<j>" for groups (both stellar fractions of
  one group stay together). Half T (train) iff the first hex digit of sha256(key, UTF-8) is in 0-7; half H
  (held-out) otherwise. If a class has no host in either half, the held-out word is NOT EVALUABLE and that is said.
- Procedure: scan each passing family on half T alone (same grid, same exact intervals, graded on T's points);
  grade every passing cell (n, ln C interval midpoint, or g_c midpoint) of T's region on half H. HELD-OUT PASSES iff
  T's region is non-empty and at least half of its cells pass all three on H. Otherwise the family reads FITTED
  ONLY. The swap (train H, test T) is reported, not graded.

## 5. P2, the cold systems (only if P1 has a passing region)

At every cell of the full-sample passing region: SPARC fraction of points condensed and G1 (rms @ U, Q8's line);
dSph G7; KiDS C2. P2 HOLDS iff, at the held-out-passing cells (or all region cells if none), the G1 line, G7 and
|C2| <= 0.05 all pass at one cell at least. Otherwise P2 FAILS (which). If P1 has no passing region on a footing, P2
reads NOT EVALUABLE and the same numbers are printed at the best-failing constants of each family, labelled
DIAGNOSTIC.

## 6. P3, gates on paper (each ends in PASSES / FAILS / NOT DECIDED with reason and file)

- **G0** (the record's G0 = G0a action and weak-field limit; G0b rules come from the action, GTL1 LEDGER lines
  28-33). Also the brief's question: does either phase need a single-valued flow that folds at shell crossing?
- **Early universe (G6a line, PA2's computation).** Cosmic mean rho_cos(z) = PA2's RHOD0 (1 + z)^3; the medium's
  dispersion scales as sigma(z) = s0 (1 + z) (collisionless, non-relativistic). For family D at the best (passing or
  best-failing) constants: scan s0 on a log grid from 1e-8 km/s to the Liouville bound of PA2's P3 at z = 0 (the
  largest s0 for which rho/sigma^3 at the cosmic mean is not below the largest condensed-system value). At each s0
  and z in {10, 100, 1089}: phase by the rule; lambda_J = PA2's `lamJ(z, cs_K(z, K_min))` if condensed (the
  galaxies' stiff EOS), `lamJ(z, sigma)` if normal. PASSES iff some s0 gives lambda_J <= 0.42/h = 0.646 Mpc at all
  three z; else FAILS. For family A: the background has no Newtonian acceleration; a perturbation's acceleration at
  z = 1089 (delta = 1e-3 on a 1 Mpc comoving scale, g = (4 pi / 3) G rho_tot,cos delta lambda_phys) is printed
  against g_c; if below, the medium is condensed early and the K_min line is applied as above.
- **Causality.** Paper: the normal phase is collisionless matter; the condensed phase's sound speed from
  P = K_min rho^3 at the densest condensed point is printed against c. PASSES iff below c everywhere graded; the
  phonon sector's light-cone question beyond that is NOT DECIDED (no action written here).
- **Outer cluster shear (G13a) and KiDS lensing beyond 0.5 Mpc (G11a).** The record's graders for these (OTA's Z
  cells; FBR1's radius groups) are not in PA2's machinery. G13a and G11a read NOT EVALUABLE here; P2's C2 is PA2's
  KiDS line, reported as the nearest proxy, not as G11a.

## 7. P4, the owner's condition

For the surviving candidate (or the class if none survives): list what makes the dark medium unlike baryonic matter,
and check whether anything used in P1-P3 needs dissipation, radiative cooling, an electromagnetic or strong coupling,
or counting in the baryon density. Note in advance: PA2's T_medium = f_h m sigma^2 assumes the medium is heated
(thermalised) in collapse; for a collisionless medium this is violent relaxation / phase mixing, not dissipation. A
rule that needs the medium to cool radiatively reads FAILS THE OWNER'S CONDITION (which property). Word: MEETS THE
CONDITION / FAILS THE OWNER'S CONDITION.

## 8. Lane word (frozen rule), per footing

- SORTS THE SYSTEMS: some family has a held-out-passing region (section 4) AND P2 HOLDS there.
- FITTED ONLY: some family passes all three in-sample, but no family passes held-out.
- NO RULE IN THIS FAMILY SORTS THEM: P1 reads PASSES TWO or FAILS for every family (D, its n = infinity row, A).
- NOT DECIDED: a family passes held-out but P2 FAILS or is not computable.
Also stated: how many new constants the best candidate carries beside the framework's (family D: C, n, plus the
dark medium's mass if the EOS is to be microscopic; family A: g_c; inherited from QX28, not new: K_min, R).

## 9. Known answers (must pass before any word is read)

- **KA1 (PA2 at n = 3).** With C = Q_m(m) (PA2's `Qm_SI`, converted to Msun kpc^-3 (km/s)^-3), the family-D layout
  at n = 3 equals PA2's `layout(P, m, "mA")` point for point on all hot, KiDS, dSph and C1 points at every PA2 interval
  midpoint, and the per-gate windows mapped back to m equal PA2's printed ones (G3 [5.252, 5.556) / [5.356, 5.762);
  G5 upper end 3.423 / 3.423; G4 none) to 1e-3 relative.
- **KA2 (ends).** All condensed (C -> 0 in D, n >= 0, restricted to rho > 0 points as PA2's m -> 0) and family A at
  g_c -> infinity (every point condensed) reproduce PA2's printed KA2 / QX28 M1 rows to 1e-3 (H3 +0.2031 / +0.1807;
  X-COP -0.2067 / 0.2897 and -0.2640 / 0.3202) on the family-A end, and PA2's m <= 1 eV row on the D end; all normal
  reproduces QX28 M2 (H3 -0.4014).
- **KA3 (equivalence b).** Family A keyed on g_N,b with g_c / (1 + R) gives the identical layout at every scan cell.
- **KA4 (large-n limit).** At n = 100 the family-D window set agrees with the n = infinity row's (same layouts reached).
- **KA5 (framework's v* rule).** This machinery does NOT reach the framework's v*-rule fails (G10c, G10d, G11a, G13a
  are graded on other data with other graders, GTL1 LEDGER); that is said, not faked. A host-level key "condensed iff
  host V_f < v*(0)" through QX28's phases is printed as a diagnostic only.

## 10. Twins (each must fail its check; a twin that does not bite is replaced before grading and recorded)

- MT1: C = Q_m with m^3 in place of m^4 -> KA1 must fail.
- MT2: condensed iff rho < C sigma^n (inverted) -> KA2's all-condensed end must fail to match.
- MT3: family A keyed on g_N,all > g_c (inverted) -> KA2's family-A end must fail.
- MT4: held-out grader that ignores the half mask -> its half-H grade equals the full-sample grade at every cell;
  the real grader must differ from the full sample at least at one cell (check H1), and the twin must not.
- MT5: Lean twin file (below) with each statement falsified must fail to compile in every theorem.

## 11. Lean

A small certificate `PA3.lean` (algebra only): the n = 3 mapping (m^4 sigma^3 < c rho iff rho / sigma^3 > m^4 / c);
the (1 + R) equivalence of family A (x < g iff (1 + R) x < (1 + R) g for R > -1); monotone nesting of the condensed
set in C at fixed n; the log form of the boundary. Compiled with `lake env lean` from `fable_independent_2026/lean_2026`
as PA2's was; `PA3_MUTATE.lean` must fail. If the toolchain does not compile within 10 minutes, that is a DEPARTURE.

## 12. Compute and rules

At most 4 processes, each under 1.5 GB, nice 17, one thread; memory_pressure free >= 35 % and free disk >= 158 GB
before each batch, else wait 3 minutes. Departures go in DEPARTURES.md, append-only, each committed alone before use.
Wording: no "confirms / supports / rules out / proves / favours / closes"; nothing is derived. Read-only outside this
folder (README.md's lane row is the one edit outside it, in its own commit).

## 13. Addendum before freezing (coordinating session, 2026-12-06 about 18:45-18:50 UTC, the owner's "swing bro")

Folded into this file because it was not yet committed. P5, P6 and the three reports of 13.3 do not change P1-P4 or
the lane word; each has its own word. Budget extended by about 40 minutes.

Seen before freezing this section: PA1 RESULT.md lines 5, 21, 35, 105-113, 145 (G5a lens/law <= 0.405 against KiDS
1.270 +- 0.207 / 1.161 +- 0.189; MT5); GTL1 LEDGER lines 17, 38-41, 74-75 (G11c: V3WC:95 |A - 1| <= 2 sigma_tot on D1,
D2; V3W:22 A = 1.129 +- 0.206 / 1.035 +- 0.187; GH1; G4 c_T window [-3e-15, 7e-16]); QX8's `fit_one`, `pooled`,
`line` (line = rms <= 0.110 and 0.50 <= U median <= 0.80).

**A fact about the machinery, stated before any number (it bears on the addendum's wording).** QX28's condensed phase,
which PA2 and P1 here use, is already g = glaw(g_N,b) + G M_TF(<r) / r^2: the condensed core's own gravity is ON in
every condensed point graded in P1 and P2, and PA2's SPARC 0.0591 / 0.0621 includes it. The normal phase is Newtonian
with (1 + R) M_b traced on the baryons. So PA2's numbers are the f = 1 end of P5 at R = 5.562, not its f = 0 end.

### 13.1 P5, the halo double-counting test (the pasted "Kill Test 2")

- Stars feel g = glaw(g_N,b) + f g_med(r), on every SPARC point (all condensed), graded with PA2's `g1` (QX8's fit
  over Upsilon, its pooled rms, U median and `line`) and also the pooled weighted mean residual (log g_obs - log g_pred
  at each galaxy's best Upsilon), and the rms against the 0.0660 dex line the addendum names (the framework's G10a
  line, GTL1 LEDGER line 60), each reported; the gate for P5's word is rms <= 0.0660 AND Q8's U window [0.50, 0.80].
- Profiles: (P5-TF) the TF core of P = K_min rho^3 in hydrostatic balance (QX28's `solve_tf`) with total mass
  5.41 M_b (the record's budget; the "region the galaxy drew from" read as the whole TF core, which ends inside r_ta),
  normalisation scaled by f; (P5-TF562) the same at R = 5.562 (QX28's / PA2's); (P5-trace) the medium traced on the
  baryons, 5.41 M_b(<r) (the normal phase's tracing), scaled by f. f grid: 0, 0.01, 0.02, 0.05, 0.1, 0.2, ..., 1.0.
- Known answers: KA-P5a: P5-TF562 at f = 1 reproduces PA2's 0.0591 @ 0.58 / 0.0621 @ 0.51 to 1e-4 (the addendum
  named f = 0 for this; per the fact above that is a departure from its wording, recorded here, not a later change).
  KA-P5b: f = 0 is the law alone; it is printed and must equal the P5-trace and P5-TF rows at f = 0 exactly.
- Twin MT-P5: the medium's acceleration added with the wrong radial power (G M / r in place of G M / r^2, in kpc
  units) must change the f = 1 rms by more than 0.005 dex.
- Reported per footing and profile: rms, mean offset and U against f; the largest f keeping the gate; M_med / M_b
  inside r_opt = 3.2 R_d at that f (median over galaxies). Word (graded on P5-TF; the other two reported):
  SURVIVES (f = 1 keeps the gate) / NEEDS A LIGHT CORE (largest f, if > 0.05) / FAILS (no f above 0.05 keeps it).

### 13.2 P6, the lensing test (the pasted "Kill Test 3")

- (a) Paper calculation: null geodesics under g~ = A^2(phi) g (conformal invariance of ds^2 = 0 and of null geodesics
  up to affine parameter). Word for the claim: CHECKED or WRONG.
- (b) Lensing acceleration = g_N,b + f g_med (light does not feel the law's extra force if (a) holds and the force is
  carried only by a conformal coupling); dynamics = glaw(g_N,b) + f g_med. Ratio M_lens / M_dyn = g_lens / g_dyn at 10,
  30, 100 kpc for M_b = 1e9, 1e10, 1e11 Msun (QX28's `expdisc(M_b, 3.2 rd_of(M_b))`), at f = 1 and at P5's largest f
  (P5-TF profile).
- (c) Grading. G11c's own line (V3WC:95, |A - 1| <= 2 sigma_tot on D1, D2) rests on V3W's amplitude fit; its inputs
  are loaded only if found on disk and loadable within 15 minutes, else G11c's line reads NOT EVALUABLE here. Graded
  in any case, on data already in PA2's machinery: the 59 KiDS lens points (lensing g_obs) with the lens prediction
  g_N,b + f g_med (P5-TF, all points of each lens), against QX28's C2 line |C2| <= 0.05 (PA2's C2, base subtracted),
  and PA1's G5a number quoted beside (not re-run).
- (d) Paper: what a disformal coupling must do for light to feel the law-like force, and the GW-speed constraint
  (the record's G4 window [-3e-15, 7e-16]).
- Known answer KA-P6: with the law's extra force put into the lens prediction (light feels everything), the lens
  shift equals the condensed-phase dynamics shift d_c's mean over the KiDS points to 1e-9. Twin MT-P6: dropping f g_med
  from the lens prediction at f = 1 must move C2 by more than 0.01.
- Word: LENSING MATCHES DYNAMICS / LENSING FALLS SHORT BY (number, radius) / NOT EVALUABLE.

### 13.3 Three reports for P1 (reporting only, each with a word)

1. **Slope.** The n interval of the passing region (or the best-failing n). Word: CONDENSATION-LIKE (the region
   contains n = 3 with density favouring the condensed phase, i.e. condensed above rho = C sigma^n) / EMPIRICAL
   CLASSIFIER (passes only at n far from 3, taken as |n - 3| > 1, or with the density dependence reversed). Also the
   side of the boundary for massive spirals (SPARC galaxies with V_flat 250-300 km/s, all their points) and low-mass
   ellipticals (the 3 ellipticals of lowest M_b), flagged if on the same side.
2. **No switched-off halo.** RESULT.md's first screen states how each phase was graded (condensed: law + the TF core's
   own gravity; normal: Newtonian + traced collisionless halo). A P1 or P2 pass without P5's SURVIVES is labelled PASS
   WITH THE CORE'S GRAVITY SWITCHED OFF; since the core's gravity is on in P1 / P2 here, that label applies only if
   P5-TF reads otherwise at R = 5.41.
3. **Acceleration key against phase-space keys on the held-out half.** Whether or not anything passes: on half T find
   each family's best constants (passing cell nearest the region's centre, else best-failing by section 3's rule);
   grade on half H; report gates passed and largest violation. Word: ACCELERATION KEY DOES AS WELL OR BETTER (passes on
   H at least as many of H3-H5, ties broken by the smaller largest violation) / PHASE-SPACE KEY DOES BETTER / NEITHER
   PASSES (neither passes all three on H; the comparison of gate counts is still printed). If the acceleration key does
   as well or better, RESULT.md says the sorting is then not evidence of a thermal or phase-space transition.

### 13.4 One pasted number, checked before printing

a0 = alpha^3 Lambda_s^2 / M_Pl with Lambda_s set to the dark-energy scale -> a0 = alpha^3 c^2 sqrt(Lambda) -> kappa =
sqrt(8 pi) alpha^3 = 5.01 alpha^3, and kappa = 1/2 needs alpha = 0.46. Checked in `pa3_p56.py` in SI against the
record's a0 = kappa c sqrt(G rho_Lambda), with both Planck-mass conventions (reduced and not) printed. Word: ARITHMETIC
HOLDS (under which convention) / ARITHMETIC WRONG. Either way alpha is a free coupling: a TRADE, not a reason for 1/2.

kappa = 1/2 and 5.41 FITTED. Adopts nothing.
