# NED3 frozen criteria: the two surviving mechanisms on a framework-native layout

kappa = 1/2 FITTED; not theory closed. Adopts nothing. An audit of candidates, not a construction. Untracked lane
(commit freeze until Gaia DR4); nothing committed. Cold dark energy is a gravitating field component, never a
particle. Footings canonical / alt, never pooled. Written 2026-11-20 before any script of this lane exists and before
any graded number of this lane.

A candidate that passes here is still a candidate. Nothing here can say the data favour the framework.

## 0. Inputs and what was read

- NED2 (`../NED2_second_law_mutation_search/`): its criteria (sha256 ecb4a36f...), `RESULT.md`, `audit.json` (the 62
  formulas that passed its post hoc audit pass on both footings; the 130 frozen survivors), its engine. NED2's files are
  not edited; the engine is copied here (`ned3_core.py`) with the two changes of section 5.
- The record's collapse lanes: FLD1 (`fable52_push/FLD1_fold_reach/`: `fld1_shells.py`, `RESULT.md`, run files), COL1's
  library `col1_lib.py`, GCR1 (`../GCR1_gated_collapse_run/`: `gcr1_lib.py`, `gcr1_run.py`, `RESULT.md`, run files),
  SRH1 (`closure_2026_11_10/SRH1_settled_radius_history/`: result, `srh1_hm.py`, `srh1_forest.py`, `srh1_rc.json`), FRZ1
  (`frz1_hm.py`, `frz1_forest.py` headers).
- Numbers seen before freezing: NED2's windows under the reference layout; FLD1's and GCR1's record numbers; the two
  RC100 galaxies that bind SRH1's G2 (zC 405226: z 2.29, log M_b 10.19, 2.2 R_e = 0.3912 R_fold; zC 410041: z 2.45,
  log M_b 9.88, 0.3845). No field of this lane's native layouts has been computed or seen.

## 1. The problem, stated exactly

NED2 read a borrowed layout in three roles.
- **R1, what the key reads.** rb and db on the settled-surface grids and in gas bracket B2 came from FRZ1 / CFG556's
  halo recipe: a halo mass assigned by M_b = (1 - F_B) M_ta / X_sh with PD1's share X_sh, an NFW profile with the
  concentration relation c = 10.14 (M / 2e12)^-0.081 (1+z)^-1.01 fitted to N-body runs of cold collisionless matter in
  an LCDM cosmology, a turnaround overdensity fitted to the same kind of run, and "outer baryons trace that profile".
  None of it comes from the action or from a measured gas profile.
- **R2, the orbit count.** No = (R_ta / r)^(3/2) - 1 was NED2's own closed form: not borrowed, not derived either.
- **R3, the lines.** E1 (forest, 0.722 / 0.725) and E4 (KiDS, 1.004 / 1.050) are SRH1's edges for the family "law
  inside f R_fold, reference layout outside". E1 comes from FRZ1's halo-model forest gate (the same NFW profiles, a
  halo mass function calibrated on N-body runs, growth checked against CLASS). E4 comes from SRH1's lensing gate with
  the reference layout outside R_set. The RC100 edge is native: it is the coverage of 2.2 R_e of named galaxies by
  R_set, with FLD1's R_fold.
- Also CFG556's cosmology (an LCDM fit) entered through the mean baryon density in db.

Why it is not framework-native: the framework's cold component is the clock's charge; where it falls it is cold dust
under GR, and where it stands it is the law's halo. Neither state is an NFW halo with a fitted concentration, and
the baryons around a galaxy are not given by any halo recipe on the record.

**What this lane replaces: R1 and R2** (the fields the key reads) by native brackets. **What it cannot replace: R3
for the forest and for KiDS.** A native forest gate needs a native layout for every halo of a population and a native
abundance; the record holds only isolated spherical collapses around one point mass (FLD1, GCR1) and a forest pipeline
whose baseline is the reference. A native KiDS line needs SRH1's lensing gate re-run with a native exterior. Neither
exists. So E1 and E4 are kept as sealed and every result is labelled **NATIVE FIELDS, BORROWED LINES**; with native
lines the forest and KiDS rows are NOT EVALUABLE, and what is missing is written in the result.

## 2. Native brackets (frozen before any number)

All per footing; baryons enter as a point mass (the galaxy), as the cosmic gas carried by the falling clock, and as
measured gas where the record has it. No halo recipe.

| id | dynamics | what it assumes |
|---|---|---|
| **N1** | FLD1's shell equation, copied verbatim (COL1's law-dominated shells: point baryon mass softened at 1 kpc and ramped over 1 Gyr, the law's static field on the excess charge, reflection at the wall), start z 10, 2,400 shells | the clock falls as test shells in the law's field; the cosmic gas rides the same shells with the mass ratio omega_b / omega_d; inside the fold the gas keeps tracing the shells (collisionless sum over streams, no shock) |
| **N2** | GCR1's self-gravitating collapse, copied verbatim (mode self, instant seed, 2,000 shells, start z 10, F1A parameters) | outside the standing region the dust is stiff and cold (the candidates' own premise), so it self-gravitates like cold dust under GR around the point seed; each shell carries dust and diffuse baryons in the cosmic ratio; no shock |
| **M1, M2** | at z 0.3 the measured gas: HGE1's beta model (beta 0.43, r_c 5 kpc, M(< 200 kpc) = 2.3e10, 1.0e11, 1.8e11 Msun; PROVISIONAL as HGE1 marks it; extrapolated beyond 200 kpc); at z >= 2.2 the gas of N1 (M1) or N2 (M2); the orbit count from N1 or N2 at every epoch | hot-gas halos as measured today, infalling gas early. A bracket passes if any of the three normalisations gives a window |

- **Fields.** From a snapshot of shell radii r_i, diffuse-baryon masses m_i and orbit counts N_i:
  rho_b(r) = sum_i m_i K(ln r - ln r_i) / (4 pi r^3), K a unit Gaussian in ln r of width 0.1; delta_b = rho_b over the
  run's own mean diffuse-baryon density at that redshift; N_orb(r) = the m K weighted mean of N_i.
- **Orbit count of a shell:** from its own first turnaround (v <= 0), N_i = Int sqrt(|g| / r) dt / (2 pi), g the
  shell's total acceleration: orbits at the local circular rate, which is K2-N's rate sqrt(G rho) / (2 pi) with rho
  the mean enclosed gravitating density (up to the factor sqrt(4 pi / 3)).
- **Graded set:** N1, N2, M1, M2. **Reported only:** N1 and N2 started at z 30; kernel widths 0.05 and 0.2.
- Masses run: log M_b 9.88, 10.0, 10.19, 10.45, 10.75, 10.9, 11.0. Snapshots z 2.8, 2.5, 2.45, 2.29, 2.2, 0.3.
- R_fold, the unit of the sealed lines, stays FLD1's z_i 10 table (as SRH1 and NED2 used).

## 3. What is re-graded, and how

- Candidates: the 62 (NED2's audit pass) and, beside them, the 130 (NED2's frozen survivors).
- For the 62 the standard is NED2's audit pass with the layout swapped: every NED2 gate as sealed, the settled-surface
  rows on 3,000 radii (R), the SPARC probe (B), SV5's T0.2 (C), and the galaxy-side row W1g read in the same density
  field as the surface rows (A). For the 130 the standard is NED2's frozen gates on the fine grid with the layout
  swapped (no B, no C). The one fitted constant X_c is refitted in every bracket.
- **H7/H9** as sealed: min over KiDS masses of R_set(0.3) / R_fold >= E4 and max over z 2.2, 2.5, 2.8 at log M_b 10.0 of
  R_set / R_fold <= E1, R_set the key's own outermost soft radius in the bracket's fields. No cap radius.
- **H8rc at the galaxies' own masses** (the key's own R_set(z, M), not a proxy mass): R_set(2.29, 10.19) >= 0.3912
  R_fold and R_set(2.45, 9.88) >= 0.3845 R_fold. The reference check of section 4 keeps NED2's proxy (10.45, 0.391).
- State quantities (Pi, the clock offset) stay the layout's closed forms, as in NED2.
- Reported for the two simplest members (db^2 / rb and No^2 / rb, STEP): R_set in kpc and in R_fold at every probe,
  in every bracket, at the window's centre.

## 4. Checks (all three must be reported; a failed check is reported as failed)

- **K-REF.** The reference layout put through this lane's layout interface and copied engine must return exactly
  NED2's 62 formulas on both footings (same set).
- **K-WRONG.** N1 with every radius doubled (the fields read at r / 2) must change the answer: a different number of
  passing formulas or different windows for the simplest members.
- **K-CAL.** NED2's calibration keys that read the layout must read as before in each of N1, N2, M1, M2: K2-N (No,
  STEP) FAILS AT H7/H9; K3 (db, STEP) FAILS AT H7/H9; K4 (rb^-1, STEP) FAILS AT H6. The seven keys that read no layout
  field (C1, C2, C6, C7a, C7b, C8, C10) are re-run once and must be unchanged. If a native bracket changes a label, it
  is reported as "the native layout changes the calibration", with what it means; the re-grade is still run and
  flagged.
- Shell codes: N1 must reproduce FLD1's stored R_fold and R_ta series for log M_b 10.45 (z_i 10, canonical) to 1e-6
  relative; N2 must reproduce GCR1's stored M_tot(< r) at z 0 for log M_b 10.5 (z_i 10, canonical) to 2 % at
  30-1000 kpc and its r_ta to 1 %.
- Parallel runs (up to 8 processes) must reproduce a serial run exactly on a sample of 12 formulas.

## 5. The engine copy

`ned3_core.py` is NED2's `ned2_core.py` (sha256 b4862f0d...) with two changes: H8rc takes the minimum over several
RC100 cases, each with its own line; the settled-surface cases and the KiDS soft-region rows can be supplied by a
layout. K-REF is the check that the copy grades as NED2 did.

## 6. Verdict words (frozen; per mechanism, per footing, under both readings of the time question)

Mechanisms, by the quantities in the key: **mechanism 1** contains db and not No (a collapse key with the mean baryon
density, i.e. cosmic time, in it); **mechanism 2** contains No and not db; **mixed** contains both. The simplest
members are db^2 / rb (STEP) and No^2 / rb (STEP).

- **SURVIVES THE NATIVE LAYOUT**: at least one formula of the mechanism has a non-empty window for X_c in every graded
  bracket (N1, N2, M1, M2), the same formula in all four.
- **FRAGILE**: some formula has a window in some graded bracket, but none has one in all four.
- **KILLED**: no formula has a window in any graded bracket.
- **NOT EVALUABLE**: the brackets could not be built; what is missing is stated.
Every word carries the tag NATIVE FIELDS, BORROWED LINES. Whether the simplest member itself survives is stated beside.

**The time question is not settled here.** Results are given under both readings: **strict** (time entering through
the mean baryon density counts as a closed key: every formula containing db is closed whatever the layout says, so
only mechanism 2 can stand) and **lenient** (it does not). The owner chooses.

## 7. Not run, out of scope

The forest at flux level (the record's tool, FRZ6's build, reads the reference layout; not run). SRH1's forest and
lensing gates fed with R_set(z, M) (they are reference-built; not run). Health (no principal symbol for these keys),
formation (whether a falling clock obeying the key comes to stand), W2, W3 and every T row: restated, not addressed.

## 8. Compute

Up to 8 processes, each one thread; under 200 MB written; nothing downloaded; relative paths only. No Lean.

## 9. Expectation before numbers

K-REF passes (90 %). K-CAL: K4 unchanged (95 %); K2-N and K3 unchanged in N1 and N2 (60 %; a native profile that is
not self-similar across the Lambda era could open their window). Mechanism 1 SURVIVES (55 %), FRAGILE (30 %);
mechanism 2 FRAGILE (45 %), SURVIVES (25 %), KILLED (30 %): its orbit count is now computed, not assumed.
