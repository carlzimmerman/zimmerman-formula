# NED4 frozen criteria: the plain overdensity key and mechanism 1, re-audited with measured noise and a turnaround gate

kappa = 1/2 FITTED; not theory closed. Adopts nothing. An audit of candidates, not a construction. Untracked lane
(commit freeze until Gaia DR4); nothing committed. Cold dark energy is a gravitating field component, never a
particle. Footings canonical / alt, never pooled. Written 2026-11-20 before any script of this lane exists and before
any graded number of this lane.

A candidate that passes here is still a candidate. Nothing here can say the data favour the framework.
Every result keeps NED3's tag **NATIVE FIELDS, BORROWED LINES**: the forest and KiDS lines are SRH1's.

## 0. Inputs and what was read

- NED3 (`../NED3_native_layout_audit/`): criteria (sha256 89d606ad...), result, engine copy `ned3_core.py`, shell code,
  and its N1 shell files (start z 10 and z 30), which are read read-only. NED2's `audit.json` (the 62) and
  `calibration.json`. NED2's and NED3's files are not edited.
- Numbers seen before freezing: NED3's results. In particular K3 (delta_b, STEP) read +0.005 dex on canonical in N1,
  -0.131 on alt, -0.050 / -0.046 in N2, and no failing row in M1 and M2; NED3's production N2 differed from GCR1's
  stored mass profile by 4.6 % at worst (0.9 % at the median) through 87 extra steps; N1's R_ta at z 0.3 is about
  2.04 R_fold while NED3's R_set for db^2 / rb was 2.8 R_fold in N1 and 3.0 (the grid's edge) with measured gas.
  So I expect the turnaround gate to cut in N1, M1 and M2; that is why it is frozen here, before any NED4 number.

## 1. Noise first

**N2 refinement ladder** (GCR1's loop as copied in NED3; softening, seed and start z 10 unchanged; no snapshot stops:
the only fixed stop is the end time, and snapshots are linear interpolations between the two steps around them, so
taking a snapshot cannot change the step sequence):

| level | shells | eta | largest step |
|---|---|---|---|
| L0 | 2,000 | 0.05 | 1 Myr |
| L1 | 4,000 | 0.025 | 0.5 Myr |
| L2 | 8,000 | 0.0125 | 0.25 Myr |

- **Convergence line (frozen):** for log M_b 10.5, canonical, at z 0, M_tot(< r) on GCR1's 141 radii between 30 and
  1000 kpc agrees between two successive levels to 1 % at every radius. N2 is CONVERGED AT 1 % at the finer level of
  the first pair that meets it (L0-L1, then L1-L2). If neither meets it, N2 is NOT CONVERGED AT 1 % at these levels:
  that is reported as a failed line, L2 is still used as the best level, and N2's noise is taken from L1 against L2.
- Reported beside it, no line: the same comparison for the kernel-smoothed gas density (the field the gates read)
  at every probe between 0.3 and 3 R_fold.
- **Against GCR1 (two parts).** (a) Level L0 run with GCR1's own stop list must equal GCR1's stored M_tot(< r) to 1e-9
  (the copy is exact). (b) The level used must agree with GCR1's stored profile to the same 1 % line; a miss is
  reported as GCR1's stored run not being converged at 1 %, with the size.
- **N1 noise:** NED3's N1 (start z 10, kernel 0.1) against four variants: kernel 0.05, kernel 0.2, start z 30
  (NED3's files), and a new run at half the step (every factor of FLD1's step rule halved).
- **The noise of a margin** (section 3) for a formula, footing and bracket is the largest absolute change of that
  margin among the bracket's variants: N1: the four above; N2: L1 against L2 (base L2); M1: the same four N1 variants
  as partner; M2: partner L1 against L2.

## 2. The turnaround gate (a new row, added after NED3; NOT part of SLR1's sealed sheet)

FLD1 (`fable52_push/FLD1_fold_reach/RESULT.md`): "At 100 to 1000 kpc the clock has not folded by today; by the
action's own shell dynamics it is still falling in or still expanding", and "In action (A) a free-falling clock
carries no law". The action has no standing state for a clock that is still expanding. So:

- **TA:** at z 0.3, at each KiDS lens mass (log M_b 10.75, 10.9, 11.0), the standing region may not extend past the
  layout's own turnaround radius: R_set <= R_ta. R_ta is the largest radius of a shell with v <= 0 in that layout's
  own run at that mass (N1: FLD1's definition; N2: the same on its level; M1, M2: the partner's). Bracket, reported:
  R_set <= 0.9 R_ta.
- Every result is given **without TA** (NED3's rows) and **with TA**. TA is this lane's addition, marked as such
  wherever it appears.

## 3. What is re-graded and how a margin is read

- **Formulas.** K3: delta_b to the powers 1/2, 1, 2, 3 in the five forms (20). Mechanism 1: the 23 formulas of the
  62-set that contain db and not No. The remnant of mechanism 2: No^3 / rb in the five forms (5).
- **Brackets:** N1, N2 (level L2), M1, M2 (HGE1's three normalisations; the bracket's margin is the largest of the
  three), exactly as in NED3 otherwise: same standard (NED2's audit pass with one density field: fine radial grid,
  SPARC probe, T0.2), same lines, RC100 at the two galaxies' own masses.
- **Surface margin of a formula** in a layout, in dex of radius: over every configuration (mu, X_c) that passes all
  rows other than the settled-surface rows, the largest value of the smallest of the settled-surface margins
  (H7/H9: KiDS and forest; H8rc: the two RC100 galaxies; with TA: also log10(R_ta / R_set) at the three lens masses).
  Positive means a window exists. X_c is refined to steps of 0.005 dex around the best coarse value, so the grid does
  not set the margin. If no configuration passes the other rows the margin is "none".
- **Status of a formula in a bracket:** PASS if margin > noise; FAIL if margin < -noise or the margin is "none" in
  the base and in every variant; **UNDECIDED** otherwise (inside the noise, or "none" in some runs and not in others).
  A pass or fail inside the noise is never read as a pass.

## 4. Verdict words (frozen; per group and footing, without TA and with TA)

Groups: K3; mechanism 1; the mechanism-2 remnant. For each formula count its brackets by status.
- **SURVIVES**: some formula is PASS in all four brackets.
- **KILLED**: every formula is FAIL in all four brackets.
- **UNDECIDED**: no formula is PASS in all four, but some formula has no FAIL (the noise decides).
- **FRAGILE**: otherwise (every formula fails outside the noise in at least one bracket, and something passes or is
  undecided in another).
Mechanism 1 is reported under both time readings as in NED3: **lenient** as graded; **strict** CLOSED KEY whatever
the layout says. Under the strict reading as NED3 defined it (every formula containing db is closed) K3 is closed
too; SLR2b treated K3 as open. The choice stays the owner's.

## 5. Checks (each reported; a failed check is reported as failed)

- **K-REF.** The reference layout through this lane's engine copy and interface returns NED2's 62 exactly (no TA,
  default threshold grid).
- **K-WRONG.** N1 with every radius doubled changes the answer (statuses or margins of the graded formulas).
- **K-CAL.** K2-N (No, STEP) and K4 (rb^-1, STEP) in each bracket, label and margin against noise, without TA; the
  seven keys that read no layout field unchanged from NED2. K3 is the subject of this lane.
- **N2 against GCR1** as in section 1. **N1 against FLD1:** the half-step run's R_fold and R_ta series agree with
  FLD1's stored series to 2 % at z <= 3 (reported with the size; this is also N1's step noise).
- Parallel (8 processes) equals serial on a sample.

## 6. The engine copy

`ned4_core.py` is NED3's `ned3_core.py` with three additions, none of which changes a result when unused: an explicit
threshold grid; the TA row (folded into H7/H9 when asked for); the surface margins returned for no TA, TA and the
0.9 bracket. K-REF is the check that the copy grades as before.

## 7. Out of scope, restated only

Native lines for the forest and KiDS (not buildable from the record, NED3 section 1); the forest at flux level;
health; formation; W2; W3; the T rows.

## 8. Compute

Up to 8 processes, one thread each; under 200 MB written; nothing downloaded; relative paths only. No Lean.

## 9. Expectation before numbers

N2 does not meet the 1 % line at any level (60 %): a multi-stream mass profile at fixed radius is caustic-sensitive.
The noise of a surface margin is 0.01 to 0.05 dex (60 %). K3 without TA: UNDECIDED or FRAGILE on canonical in N1
(the +0.005 is inside the noise, 80 %); overall K3 FRAGILE (50 %) or UNDECIDED (30 %). With TA, K3 and mechanism 1
lose M1 and M2 (measured gas is extended, R_set at the grid's edge; 60 %) and mechanism 1 loses N1 (R_set 2.8 against
R_ta 2.04 R_fold; 70 %), so mechanism 1 with TA: FRAGILE (55 %), KILLED (15 %), SURVIVES (20 %).
