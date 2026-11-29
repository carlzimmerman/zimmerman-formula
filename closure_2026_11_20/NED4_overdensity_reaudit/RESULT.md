kappa = 1/2 FITTED; not theory closed. Adopts nothing. An audit of candidates, not a construction.

# NED4 RESULT: the plain overdensity key and mechanism 1, re-audited with measured noise and a turnaround gate (2026-11-20)

Criteria sealed before any script (`SEAL.md`, sha256 5428cdeb...). `AMENDMENT_A1.md` was written while coding, before
anything was graded. `AMENDMENT_A2.md` is POST HOC (two failed lines, one diagnostic; it changes no label).
Untracked; nothing committed. Footings canonical / alt, never pooled. NED2's and NED3's files are untouched.

**Every word below carries NED3's tag NATIVE FIELDS, BORROWED LINES** (the forest and KiDS lines are SRH1's).
**The turnaround gate TA is a row added after NED3; it is not part of SLR1's sealed sheet.** A candidate that passes
here is still a candidate. Nothing here says the data favour the framework.

## Verdict (frozen words; canonical / alt)

| key or group | without TA | with TA (R_set <= R_ta) | with TA at 0.9 R_ta | strict time reading |
|---|---|---|---|---|
| K3, delta_b alone (20 forms) | **FRAGILE / FRAGILE** | FRAGILE / FRAGILE | FRAGILE / FRAGILE | closed by NED3's definition (SLR2b treated it as open) |
| mechanism 1 (23 formulas, lenient reading) | **SURVIVES / SURVIVES** (14 pass all four brackets) | **UNDECIDED / UNDECIDED** (none passes all four; 3 have no fail) | UNDECIDED / UNDECIDED | CLOSED KEY |
| mechanism-2 remnant No^3 / rb (5 forms) | **SURVIVES / SURVIVES** (5 of 5) | **SURVIVES / SURVIVES** (5 of 5) | SURVIVES / SURVIVES | the same (no time factor) |

- **K3 is not reopened.** It fails outside the noise in the self-gravitating layout N2 (all 20 forms, both footings,
  by about 0.03 dex against a noise of at most 0.01). It passes with measured gas (M1, M2). In N1 it is UNDECIDED on
  canonical (10 forms, +0.011 dex against 0.046) and fails on alt. NED3's canonical +0.005 was inside the noise.
- **Mechanism 1 depends on the new gate.** Without TA its simplest member db^2 / rb passes every bracket outside the
  noise. With TA it fails in both measured-gas brackets: today's measured hot gas puts its standing region past
  turnaround. Three decorated formulas stay undecided (they fail nowhere, and M1 cannot decide them).
- **The remnant of mechanism 2 passes everywhere, with and without TA**, but in M1 only at the lowest gas
  normalisation.
- The time question is still the owner's.

## 1. Noise first

| quantity | result | line |
|---|---|---|
| N2 ladder, M_tot(< r) at 30-1000 kpc, log M_b 10.5, z 0: L0 against L1 | max 5.38 %, median 0.55 %, 40 % of radii above 1 % | 1 %: **MISSED** |
| the same, L1 against L2 | max 3.98 %, median 0.36 %, 34 % above 1 % | 1 %: **MISSED** |
| N2 verdict | **NOT CONVERGED AT 1 %** at these levels; L2 used, noise from L1 against L2 (as frozen) | |
| smoothed gas density at the probes (0.3-3 R_fold), L1 against L2 | max 19.9 % / 16.6 %, median 0.30 % / 0.41 % (reported) | none |
| N2 against GCR1, (a) GCR1's own stop list | bit-identical (134,462 steps, difference 0) | 1e-9: PASS |
| N2 against GCR1, (b) L2 against GCR1's stored profile | max 4.9 %, median 1.5 % | 1 %: **MISSED**; GCR1's stored run is level L0, itself not converged at 1 % |
| N1 half step against FLD1's stored series (log M_b 10.45, z <= 3) | R_fold 5.0e-7, R_ta 7.6e-6 relative | 2 %: PASS |
| N1 half step, smoothed density and margins | identical (< 0.05 %; margins to 4 decimals) | |

- The multi-stream mass profile is caustic-sensitive at the few per cent level at every level tried. The gates read
  a smoothed density, whose median changes by 0.3-0.4 % between L1 and L2. So N2's margins move by little (noise
  mostly below 0.01 dex, at most 0.10).
- **N1's noise is modelling, not numerics** (A2): the step does not matter, the kernel width and start redshift do.
  N1 noise is typically 0.01-0.05 dex, at most 0.14.
- Turnaround radius at z 0.3 in units of FLD1's R_fold: N1 2.04 (2.06 from z 30), N2 2.90-2.91.

## 2. The turnaround gate (added after NED3)

FLD1: at 100 to 1000 kpc the clock "is still falling in or still expanding" today, and "a free-falling clock carries
no law". So the standing region may not reach past turnaround. Radius: each layout's own R_ta at the KiDS lens
masses (log M_b 10.75, 10.9, 11.0), z 0.3; M1 and M2 take their partner run's R_ta. Line R_set <= R_ta; bracket
R_set <= 0.9 R_ta. The bracket changes no word.

## 3. The simplest members: surface margin [noise] in dex of radius, and status (canonical / alt)

| key | gate | N1 | N2 | M1 | M2 |
|---|---|---|---|---|---|
| db (K3) | no TA | +0.011 [0.046] UNDECIDED / -0.098 [0.044] FAIL | -0.033 [0.007] FAIL / -0.040 [0.001] FAIL | +0.114 [0.010] PASS / +0.117 [0.007] PASS | +0.130 [0.001] PASS / +0.131 [0.001] PASS |
| db (K3) | TA | as without | as without | +0.072 [0.005] PASS / +0.071 [0.009] PASS | +0.078 [0.001] PASS / +0.077 [0.000] PASS |
| db^2 / rb | no TA | +0.082 [0.014] PASS / +0.082 [0.013] PASS | +0.107 [0.001] PASS / +0.109 [0.002] PASS | +0.082 [0.014] PASS / same | +0.107 [0.001] PASS / +0.109 [0.002] PASS |
| db^2 / rb | TA | +0.005 [0.084] UNDECIDED / same | +0.107 [0.001] PASS / +0.109 [0.002] PASS | **-0.167 [0.005] FAIL** / same | **-0.013 [0.001] FAIL** (at the grid's edge; truly lower) / same |
| No^3 / rb | no TA and TA | +0.070 [0.030] PASS / +0.061 [0.035] PASS | +0.069 [0.004] PASS / +0.070 [0.004] PASS | +0.039 [0.017] PASS / +0.024 [0.017] PASS | +0.069 [0.004] PASS / +0.070 [0.004] PASS |

- db^2 / rb with TA in N1: the variants read +0.005, +0.010, -0.006 (kernel 0.2) and +0.089 (start z 30), hence the
  noise 0.084.
- The three mechanism-1 formulas with no FAIL under TA are Pi rb^-2 db^3 (STEP) and rb^-1/2 db^2 (E, FERMI). They
  pass in N1, N2 and M2 and are UNDECIDED in M1 (+0.027 against 0.041; -0.056 against 0.089).

## 4. Windows for log10 X_c (0.005 dex grid; canonical / alt)

| key | layout | without TA | with TA |
|---|---|---|---|
| db^2 / rb | N1 (and M1, any normalisation) | [0.845, 1.010] / [1.014, 1.179] | N1 [1.000, 1.010] / [1.169, 1.179]; M1 none |
| db^2 / rb | N2 (and M2, any normalisation) | [1.080, 1.450] / [1.249, 1.619] | N2 unchanged; M2 none |
| No^3 / rb | N1; M1 low | [-1.708, -1.358] / [-1.522, -1.172]; about the same | unchanged |
| No^3 / rb | N2; M2 low and central | [-1.261, -1.121] / [-1.091, -0.951] | unchanged |
| No^3 / rb | M1 central and high; M2 high | none | none |
| db (K3) | N1 / N2 | [1.035, 1.135] / none; none / none | unchanged |
| db (K3) | M1; M2 central and high | [1.035, 1.475] both; [1.455, 1.920] / [1.450, 1.920] | M1 low only [1.25, 1.475]; M2 central [1.69, 1.92] |

**Reading, not a graded row: the fitted constant does not carry across layouts.** For db^2 / rb the N1 and N2
windows do not overlap (gap 0.07 dex on each footing); for No^3 / rb the gap is 0.10 / 0.08 dex. The frozen word asks for a
window in each bracket, not one value for all. The brackets are rival assumptions about the falling clock, so a
theory would have to pick one dynamics, and the constant with it.

## 5. Checks

| check | result |
|---|---|
| **K-REF** (reference layout through this lane's engine copy) | **PASS**: NED2's 62 exactly, both footings |
| **K-WRONG** (N1 with radii doubled) | **PASS**: the answer changes; db's margin goes +0.011 -> +0.064, db^2 / rb's +0.082 -> +0.102 |
| **K-CAL**, K2-N (No, STEP) | FAILS AT H7/H9 in every bracket, outside the noise (-0.034 to -0.151 dex, noise at most 0.044) |
| **K-CAL**, K4 (rb^-1, STEP) | still killed; FAILS AT W1g here because the audit standard folds T0.2 into W1g (A2; under NED3's standard it reads FAILS AT H6 again) |
| **K-CAL**, the seven keys that read no layout | unchanged from NED2, windows included |
| six hand-killed keys | K1, K2-N, K4, K5-A, K5-B still die; K3 is FRAGILE (killed in N2 outside the noise, alive with measured gas, undecided in N1 canonical) |
| converged N2 against GCR1 | **FAILED**: N2 did not converge at 1 % (above); the copy itself is exact |
| parallel against serial | PASS (6 formulas identical) |

## 6. What this settles and what it does not

- **K3 stays down in the native self-gravitating layout** and lives only where today's measured hot gas replaces the
  infalling gas. Its N1 pass in NED3 was noise. Under SLR2b's reading K3 is FRAGILE, not reopened.
- **Mechanism 1 survives only without the turnaround gate.** With it, its simplest member fails with measured gas,
  and the group reads UNDECIDED. NED3's flag (standing region past turnaround in N1 and with measured gas) was the
  decisive one.
- **What is left that passes everything here, with and without the new gate, outside the noise, on both footings:
  the five forms of No^3 / rb** (orbits cubed over the local baryon density in rho_DE units, one fitted constant).
  It has no time factor, so the strict reading does not close it. Caveats: M1 rests on the lowest gas normalisation;
  its constant differs between N1 and N2; it rests on SRH1's borrowed forest and KiDS lines; health, formation, W2,
  W3 and the T rows are untouched. By SLR1's sheet it is PARTIAL (W1 ONLY).

## 7. Not run, out of scope (restated)

Native forest and KiDS lines (not buildable from the record, NED3 section 1); the forest at flux level; health;
formation; W2; W3; the T rows.

## Disclosures

- A1 before any grade: threshold refinement to 0.005 dex; R_ta definitions; how M1 and M2 pair with their partners.
  A2 post hoc: two failed lines (N2 convergence; GCR1 part b), the K4 standard diagnostic, N1's noise is modelling,
  the grid-limited TA margin.
- My expectation before numbers: N2 not converged at 1 % (it was not); margin noise 0.01-0.05 dex (mostly; up to
  0.14); K3 FRAGILE or UNDECIDED (FRAGILE); with TA mechanism 1 FRAGILE at 55 % (it reads UNDECIDED, because three
  formulas cannot be decided in M1); I did not expect the remnant to pass every bracket with TA.
- Assumptions leaned on: as NED3 (gas rides the shells without a shock; HGE1's beta model beyond 200 kpc;
  spherical isolated collapse; FLD1's R_fold as the unit); TA uses each layout's own R_ta.
- No Lean. Nothing downloaded. Nothing committed.

## Reproduce (from this folder)

    nice -n 10 python3 ned4_shells.py     # N2 ladder L0-L2, N2 with GCR1's stops, N1 half step; 8 processes
    nice -n 10 python3 ned4_run.py        # noise, checks, re-grade; 8 processes -> ned4.out, ned4_results.json

## Files and compute

`FROZEN_CRITERIA.md`, `SEAL.md`, `AMENDMENT_A1.md`, `AMENDMENT_A2.md`; `ned4_shells.py`, `ned4_core.py` (engine copy),
`core_diff_from_ned3.txt`, `ned4_run.py`; `shells/` (60 files, 18 MB), `run_shells.txt`; `ned4.out`, `run_ned4.txt`,
`ned4_results.json`; `k4_standard_diagnostic.txt`. Reads NED3's N1 shell files read-only.
Compute from the stage logs: shells 798 s wall on 8 processes (N2 at L2: up to 990,000 steps and 316 s a run);
re-grade and checks 131 s wall on 8 processes; diagnostics under a minute. 19 MB written.

kappa = 1/2 FITTED; not theory closed. Adopts nothing. An audit of candidates, not a construction.
