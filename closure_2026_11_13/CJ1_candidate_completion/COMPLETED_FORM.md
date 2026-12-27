# CJ1: the completed form (form B with a candidate sixth rule)

**This is the record's theory with its sixth rule filled by a candidate; a completed statement, not a confirmed theory;
NOT ADOPTED: adopting it is the owner's decision.**

2026-11-13. An assembly, not a lane: it computes nothing new, freezes nothing and relabels nothing. Every word and number
below is quoted from a committed file named beside it. Footings are canonical (a0 = 9.3603e-11 m/s^2) / alt
(1.1312e-10 m/s^2), side by side, never pooled. Cold dark energy is this record's name for a gravitating field component
with w close to 0 at the cosmic amount; it is not a particle and not matter. Nothing here says the data favour the
framework. The scorecard is in `SCORECARD.md` beside this file.

## The six rules

Rules 1 to 5 are PAPER72 v1.2, Section 7.1, in its own order
(`qwen_claude_field_theory/papers_2026/PAPER72_law_with_cold_dark_energy_counted_once_2026.tex`). Rule 6 is the
crossing-speed joint as lanes JNT2 and JNT2R built it (`closure_2026_11_13/JNT2_crossing_speed_joint/`,
`closure_2026_11_13/JNT2R_blind_crossing_speed_joint/`).

1. **Fields.** The metric, one clock field that picks a slicing, and a polarization on its slices. Matter couples to the
   metric only. The action is lane QX17's action (A), which is PAPER70's.
2. **One conserved charge (the cold component and its share).** The clock equation is a conserved current. The universe
   carries X = 5.41 units of its charge per unit of baryons: Omega_c / Omega_b = 5.41, FITTED (to the CMB; CO2 refits it
   at 5.411 / 5.412). In the action it is an integration constant.
3. **Falling clock.** Where the clock free-falls with the expansion the charge is cold dust (w = 0). This is the cold
   component of cosmology.
4. **Standing clock (the law).** Where the clock stands still around baryons its own equations give the law
   g^2 / (a0 + g) = g_Newton, that is g = [g_N + sqrt(g_N^2 + 4 g_N a0)] / 2, with
   a0 = kappa c sqrt(G rho_DE) and kappa = 1/2 FITTED. The halo is the charge itself and gravitates and lenses as mass.
5. **Counted once.** A halo is made of the charge its region brought. A hot system holds 5.41 times the baryons that fell
   into it. A body that brought no charge has no halo. (The hot branch is a rule, not a solution of the action.)
6. **The joint (CANDIDATE: the crossing-speed joint).** The law's layout holds inside
   R_set = f x R_fold
   in systems slower than
   v*(z) = v*(0) H0 / H(z),  v*(0) = a0 / (10 (1 + X) H0) = 668.5 / 807.9 km/s (669 / 808 rounded).
   Faster systems keep their share as cold dust in the reference layout (the record's cold reference profile) at every
   radius. Beyond R_set in slow systems the cold dust also keeps the reference layout, joined at R_set by FZS1's
   junction. R_fold is FLD1's fold radius at the system's own baryon mass and redshift. f is a constant (below).
   A system's speed is the lemma's virial speed v_L = (10 G (1 + X) M_b H(z))^(1/3) (M200c for haloes); the measured
   speed is a bracket. Equivalently, a system is above iff M_b > M_b*(z) = v*(z)^4 / (G a0): log M_b* = 13.21 / 13.45
   today, 12.19 / 12.44 at z 1, 11.28 / 11.53 at z 2. H(z) is flat with Omega_Lambda 0.6847 and H0 67.4; a0 is held
   constant in z.

**Where v* comes from (corrected 2026-11-14).** Route D check C5 (`fable52_push/SHAPE_search/route_D_dark_energy_column.md`,
section 3.3): the 200c virial relation gives v_200^3 = 10 G q M_b H with q = 1 + X, while the law's asymptotic flat speed
obeys v_flat^4 = G M_b a0. "With the cosmic share the two meet at one speed only, 669 / 808 km/s." This is an algebraic
speed intersection, not a derivation of a transition or of which side can afford the law's halo. It still carries both
fitted constants (kappa through a0, and X).

The previous mass-budget explanation reversed the implication at a common radius. Assuming the same M_b is enclosed
at r_200 = v_200 / (10 H), the deep-law effective total mass divided by the available q M_b is sqrt(v* / v_200).
Thus it is larger, not smaller, below v*. For the exact simple law in rule 4 the ratio is
[1 + sqrt(1 + 4 q^2 v* / v_200)] / (2 q), with equality at v_200 = q v* / (q - 1), about 1.18484 v* for X = 5.41.
This same-radius comparison is conditional; it is not the budget of a law truncated before r_200. The latter must use
the actual enclosed profile, the patch's conserved charge and a consistent definition of its baryons.

**Implementation correction, 2026-11-14.** FZS1's original junction multiplies the inner cold profile by
s = C_reference(R_set) / C_B(R_set). It conserves that enclosed mass but preserves the original inner force law only
when s = 1 (or the cold contribution vanishes). Accordingly the rules above record the candidate as originally stated;
their phrases "the law's layout" and the scorecard's inherited "EQUALS THE LAW" are not an established equivalence for
the rescaled implementation. XJ1's later exact junction instead preserves the supplied B interior without this
rescaling and redistributes the remaining charge outside. Whether B itself satisfies the algebraic law is a separate
check. Its caustic choices are post hoc, and its own result does not derive a dynamical transition. The
independent calculation and closure checks are in `codex_mass_budget_2026_11_14/`; no historical lane label is changed.

## Every number in the theory

| number | value (canonical / alt) | status | where it comes from |
|---|---|---|---|
| kappa | 1/2 | FITTED | rule 4; KAP1 "KAPPA NOT DERIVED", OUT4 "KAPPA NOT DERIVED (FITTED)" |
| X, the share | 5.41 (5.410 / 5.412 in CO1; 5.411 / 5.412 in CO2) | FITTED | rule 2; R541A to R541E: four EXCLUDED, one TRADES |
| v*(0) | 668.5 / 807.9 km/s | ALGEBRAIC SPEED INTERSECTION | the lemma above (route D, C5); recomputed in SI by JNT2 and JNT2R; not a derived switch |
| v*(z) scaling | 1 / E(z): 373.3 / 451.1 at z 1, 220.4 / 266.4 at z 2, 177.4 / 214.4 at z 2.5 | ALGEBRAIC SCALING | the same speed intersection with H(z) in place of H0; a0 constant |
| f | ungraded window [1.25, 2] in both builds on both footings; JNT2 alone reads [1.25, 3] canonical | EXPLORATORY, JUNCTION-DEPENDENT | historical scan of the rescaled junction; not an established interval for the exact law |
| R_fold | e.g. 169 kpc today at log M_b 10.7 (canonical; alt within 0.5 %) | TAKEN FROM A LANE'S CONSTRUCTION | FLD1, see below |

**f, edge by edge.** Both builds report the window as ungraded, with the coverage line G2 (which fails) set aside.
- Lower edge 1.25 in both builds and on both footings: set by G4, KiDS early-type lensing at 1.6 R_h, which fails at
  f = 0.75 and 1 (+2.003 / +2.037 sigma at f 1) and passes from 1.25. The blind re-grade of that gate, SRH1R, found it
  passes at f = 0.05 and with the reference everywhere: the gate cannot see f. So the lower edge rests on a gate a
  blind build could not reproduce as a function of f.
- Upper edge: the forest at matter level at f = 3. JNT2 reads 1.99 (holds) canonical and 6.43 (fails) alt; JNT2R reads
  17.6 / 29.2 (both fail). So the upper edge is 2 in JNT2R on both footings and in JNT2 on alt; JNT2's canonical 3 is not
  agreed. The cause of the difference was not traced. f between 2 and 3 was not run.
- Beside it, ungraded and for the unsplit settled family only: SRF1R's flux-level window [1.004, 3.16] / [1.050, 3.21].
- Update 2026-11-13 (FRZ6, flux level, 12 seeds at z 2.2): the split holds at f = 2 and f = 3 on both footings, three of
  the four FRAGILE to halving the gas smoothing scale, and is not resolved at f = 1.25. So at flux level the forest does
  not cap f at 2. The blind FRZ6R, later the same day, reads NO VERDICT as frozen on every split case (one of its twins
  does not bite); its numbers are under the gate and its control fails. So the hold is a hit that the blind build neither
  confirmed as a label nor contradicted.
- Update 2026-11-14 (FWN1, flux level, 12 seeds at z 2.2, FRZ6's build): the split FAILS at f = 10 and with no settled
  radius at all (184 / 234 and 200 / 251 against the gate of 4), and is unresolved at f = 5 (8.1 / 9.5). By interpolation
  the forest's upper edge for f lies between about 3.4 and 5.2. So rule 6 needs its settled radius: the crossing speed
  alone does not pass the forest. The window, ungraded, is 1.25 (from a gate that cannot see f) to between 3 and 5.
- Update 2026-11-14, later (blind FWN1R, its own FRZ6R build, 4 seeds in all 12 bins): the fails at f = 10 and with no
  settled radius are confirmed on both footings (194 / 288 and 215 / 315), neither FRAGILE. At f = 5 the two builds
  agree in size (8.1 / 9.5 and 8.8 / 10.9) and differ in word: FWN1 NO VERDICT, FWN1R FAILS, FRAGILE, changing sides
  within the measured range of the gas smoothing scale. By interpolation the ceiling is 3.6 / 3.4 in FWN1 and 4.2 / 4.1
  in FWN1R; without interpolation it lies between 3 and 5. The window is unchanged.
- Update 2026-11-14, later still (FWN2, not blind; f = 4 in both builds, f = 3.5 and 4.5 in FWN1R's build): as a read
  across f = 4 is NOT RESOLVED on both footings. FWN1's build cannot tell (4.34 / 5.37, error 1.10 / 1.33). FWN1R's build
  holds on canonical (3.18, FRAGILE) and reads NO VERDICT on alt (3.71; with twice its error 4.035). In FWN1R's build
  the split holds at f = 3.5 (1.50 / 1.78) and fails at f = 4.5 (5.62 / 6.62), every label FRAGILE to the gas smoothing
  scale and gamma. With f = 4 run, the ceiling by interpolation is 3.5 / 3.4 in FWN1's build and 4.1 / 4.0 in FWN1R's.
  The window, ungraded, is 1.25 (from a gate that cannot see f) to about 4. The holds are hits, not passes.
- Update 2026-11-14, XJ1 and CSD1: every number above is for FZS1's junction, which multiplies the law's halo inside
  R_set by 0.48 to 1.83. With the law unscaled inside, f = 2 and 3 fail the forest at flux level on both footings and
  the fold itself is unresolved on canonical and fails on alt. Post hoc, the law inside the second or third caustic of
  the clock (0.60 to 0.68 and 0.47 to 0.54 of R_fold, with no constant) holds, the third under every bracket. These are
  hits in one build, and drawn profiles: the clock's own flow delivers 1 to 12 % of the charge the law's halo needs
  inside the caustic. The candidate statement is
  `closure_2026_11_14/XJ1_exact_junction_zero_velocity_surface/COMPLETED_FORM_V2_CANDIDATE.md`; NOT ADOPTED.

**R_fold, and what FLD1 assumes.** FLD1 (`fable52_push/FLD1_fold_reach/RESULT.md`, label DOES NOT / DOES NOT) follows
independent radial shells of a clock that starts as cold dust in the Hubble flow at z = 10 around a softened point mass
of baryons switched on over 1 Gyr, in the law's static field, with a reflection radius at the centre. R_fold is how far
shells have crossed. Its own limits: spherical symmetry (mergers and filaments may reach further, not computed); the
shell equation is exact only up to the first crossing, and behind the fold the action gives no answer (COL1); no discs,
gas or feedback. R_fold is about 0.52 of the turnaround radius today and grows roughly as M_b^(1/3).

## What is not derived

- **The two constants.** kappa = 1/2 and X = 5.41 are fitted. No lane derives either (KAP1, OUT4, R541A to R541E). v*
  inherits both.
- **Why the settled region is f times the fold radius.** The settled-radius family was chosen after the forest row
  failed (FRZ1), so it is post hoc. Nothing derives R_set = f R_fold, and f is a constant read from data, not computed.
- **How a falling clock becomes a standing one.** Rule 6 here says where each layout holds; it is a rule, not an
  equation. COL1: the falling clock folds at the centre and the equations give no answer beyond (BREAKS DOWN). No
  settling route tried reaches the static state (SET1, AKS1, VSH1, VSJ1, EDG1, CLOSE-1).
- **Why the boundary is sharp.** The candidate switches layouts at v*(z) with nothing in between; nothing derives a
  sharp switch or its width.
- **The medium.** Not identified (FINAL-7 NO MEDIUM; NBC1, ELA1, STR1, OUT5, TOE0 and the media survey of Section 7.3).
- **The kinetic function.** Not fixed; the one named function FOLDS (CLOSE-1).
- **Untouched open items of PAPER72 Section 5:** stability beyond a point mass (a disc in an external field NO VERDICT,
  STABLE excluded; a disc's own centre open; nonlinear outcome EFN1 NO VERDICT); one dust term for the CMB, clusters and
  galaxies (MK1, MK2 NO VALUE; PIK2 CMB-ONLY); clusters are not a static-clock state (CLS1 NO STATE; CLS2 NO CANDIDATE);
  groups untested from below (GO1, GO2 NOT EVALUABLE); the richest clusters at the ceiling; the Bullet's stripped gas;
  the ultra-faints and M31's bright dwarfs; DF2 and DF4; the outer cluster shear; the weak-lensing amplitude.

## What the completed form says that neither rival says (LISTED ONLY; sealed nowhere, entered in no registry)

The two rivals are the earlier split at FRZ1's constant v_stiff (265.8 / 288.1 km/s; SRJ2) and the unsplit settled
family (the law everywhere inside f R_fold). These statements are JNT2's own list, with membership from JNT2, JNT2R, DSC1
and LNJ1. DPR1 found no dated distinctive prediction for form B as adopted; the statements below belong to the candidate
only.

1. **The switch speed falls as 1 / H(z).** 669 / 808 km/s at z 0, 373 / 451 at z 1, 220 / 266 at z 2. In baryon mass the
   switch falls from log M_b 13.2 / 13.5 today to 11.3 / 11.5 at z 2. v_stiff is constant in z; the unsplit family has no
   switch.
   *Systems near it:* massive star-forming discs at z 2 to 2.5 (10 / 2 RC100 discs above; 33 / 25 within 20 % on
   measured speed); DSC1's zC 406690 sits on the edge (log M_b 11.15 against log M* 11.13).
   *What would decide it:* resolved rotation curves of z about 2 discs reaching beyond about 3 R_1/2, with measured gas
   profiles, on both sides of log M_b 11.3 / 11.5 (DSC1's named need). Above: the reference layout (a cold-dust halo at
   the full share). Below: the law. DSC1 now reads the first as holding (fragile, amplitude only) and the second as
   failing (fragile). The blind DSC1R (2026-11-13) reads NO POWER above and the law holding below, both fragile:
   neither is decided.
2. **Today no galaxy switches, but groups sit at the edge.** SPARC: 0 of 175 above (largest Vflat 332). Lovisari groups
   v200 353 to 666 against v* about 661: canonical IC1633 at 666 in JNT2 and none above in JNT2R (largest 658); 7 / 1
   groups within 20 % on the model speed. X-COP clusters (v200 at least 1247, about 1.9 v*) keep the cold dust.
   *What would decide it:* the mass profile of groups and poor clusters across v*(0) (our range: roughly 500 to 900
   km/s, not a lane's number) out to
   turnaround, from lensing with a baryon census (thermal SZ, X-ray, stars): the candidate says the outer profile changes
   from the law's layout to the reference across that speed. GO1 and GO2 could not reach turnaround.
3. **The forest's switch halo mass falls with redshift.** From about 6e11 at z 2.2 to 3e10 Msun/h at z 4.4 (canonical;
   1e12 to 5e10 alt); haloes above are pure reference. v_stiff switches at a nearly constant 1e12; the unsplit family
   gives every halo the law (and fails at matter level, FZS1).
   *What would decide it:* the forest at flux level with this split, on a hydrodynamic model that sets the gas
   smoothing scale, in a box of at least about 50 Mpc/h and with 6 to 18 seeds at z 2.2 (FRZ3R, FRZ4). Not run on a hydrodynamic model.
   Update 2026-11-13: FRZ6 ran the split in the record's own FGPA build with 12 seeds at z 2.2; see the f section above.
4. **Strong lenses at intermediate redshift are almost all below the switch.** 26 / 0 of 6,173 Euclid lenses are above
   v*(z) on the model speed, all at z_l 1.09 to 1.72 (LNJ1). The candidate therefore says the wide-lens ceiling break is
   not its switch (LNJ1 confirms on its own rule) and must come from mass the lens galaxy's baryons do not carry.
   *What would decide it:* the group mass along wide-lens sightlines (EUC6's richer environments; members, intragroup
   gas and light, line of sight).
   Update 2026-11-14: WLG1 and the blind WLG1R counted the members. Lens and members alone are slow on both footings; with
   ESZ1's one stacked gas value given to every wide lens, canonical reads fast with the halo fitting only for sources at
   infinity (a hit in one build, FRAGILE; the blind build reads NOT EVALUABLE and confirms the numbers, not the label)
   and alt reads too slow. What decides it now is per-lens group gas masses and certified source redshifts (scorecard
   row 40).

## Where the candidate stands, in one paragraph

It FAILS AS FROZEN in both builds, on one line: coverage of 10 / 2 RC100 discs at z 2.1 to 2.5 that the joint hands
to the cold dust while the coverage line asks for the law, where RC100's single point has no power to tell the layouts
apart (SRJ3). Its passes are TRIVIAL (forest at matter level, X-COP, the CMB rows) or EQUAL TO THE LAW (SPARC, KiDS,
the Milky Way, groups), and the one row that sets the lower edge of f cannot see f in a blind build. Its one
non-trivial data hit, DSC1 on three resolved z about 2 discs above v*, is fragile and rests on amplitude only, and the
same lane reads the law failing below v*. No hit has had an independent blind re-grade that confirmed it. (Update
2026-11-13: the blind re-grade DSC1R confirms neither reading. It reads NO POWER above and LAW HOLDS BELOW, both
FRAGILE, on both footings; above, the difference from DSC1 is how many digitised points count as independent, and
below it is the decision line. Later the same day FRZ6 graded the split at flux level: the forest row holds at f = 2 and
f = 3, fragile; a hold there means the layout is not excluded, not that it is preferred. The blind FRZ6R then read NO VERDICT
as frozen, with its numbers under the gate: the hold is not confirmed as a label and not contradicted.) Doubling v*
would restore coverage and break the forest, so rescuing the coverage line needs a fitted constant between 1 and 2 v*.
What holds, with its scope: with no new constant it keeps every z = 0 galaxy, every KiDS lens and the groups on the law,
every X-COP cluster on the reference, the forest at matter level trivial up to f 2, and it removes SRJ2's problem with
massive SPARC spirals (none is above v*; on them the law fits, fragile, canonical, per the blind JNT1R).

Update 2026-11-14 (blind RB1R and RB2R; scorecard rows 15 and 36). X-COP's two-sided amount is re-sourced: the scorecard
had quoted a reading with half the share kept out of the cluster core, which is not form B. Under form B the retained
fraction at the last radius is 1.095 [0.885, 1.259] in two builds, inside both of RB1's frozen lines and at the ceiling;
it is over the ceiling at R500 and with masses that do not assume hydrostatic equilibrium. The row now reads DEPENDS ON
AN UNTESTED ASSUMPTION (the hydrostatic mass to about 10 per cent). The fail on DF2, DF4, NGC 147 and IC 1613 is confirmed
by a second build on both footings. Rule 6 touches neither row.

Update 2026-11-14, later (scorecard row 35, on the owner's decision). The ultra-faints and M31's bright dwarfs now read
NO POWER: the fail used measurement scatter only, and under the blind DSB1's systematics budget, and under DG1's, no
class fails and none could detect 0.30 dex. The medians stay high; this is not a pass. The rows that still fail are the
outer cluster shear (20), the halo stars with the measured slope (28, under review by a blind lane) and DF2, DF4,
NGC 147 and IC 1613 (36).

Update 2026-11-14, later still (scorecard row 28, on the owner's decision, after the blind RRL3R). The halo-star row now
reads DEPENDS ON AN UNTESTED ASSUMPTION: the 40 to 55 kpc fail holds with one constant anisotropy and goes with the
anisotropy measured per bin, each in two builds, one of them blind; the gate has power under the measured convention;
every reading is FRAGILE, and DESI's NFW moves with the framework. It is not a pass. The rows that still fail are the
outer cluster shear (20) and DF2, DF4, NGC 147 and IC 1613 (36).

Update 2026-12-27 (scorecard row 35, on Carl's decision,
`closure_2026_12_27/DSB2_satellites_with_the_short_range_stiffness/CARLS_DECISION_2026-12-27_ROW_35_FAILS.md`).
The Milky Way's ultra-faint satellites read FAILS again, on both footings. The budget behind NO POWER had left out the
short-range stiffness of the form's own action (L* = 25 pc). With it in, and the same budget, they sit above the form by
+1.18 [+0.39, +2.05] / +1.18 [+0.38, +2.02] dex (DSB2; not blind, one program). M31's bright dwarfs, in the same row, keep
NO POWER. As the scorecard stands on this date, the rows that fail on both footings are the outer cluster shear (20), the
weak-lensing amplitude (25, placed 2026-11-29), these satellites (35) and DF2, DF4, NGC 147 and IC 1613 (36); on alt also
the forest at matter level (21).

kappa = 1/2 FITTED; not theory closed. Adopts nothing.
