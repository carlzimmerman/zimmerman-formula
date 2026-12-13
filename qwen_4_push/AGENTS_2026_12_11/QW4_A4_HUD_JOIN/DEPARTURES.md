# QW4_A4_HUD_JOIN DEPARTURES

Every departure from `FROZEN_CRITERIA.md` (committed alone at d7b4da9e38). Nothing here changes the frozen
question, the radius, the density estimators, the power floor, the words, the hash rule, the controls or the twins.
No frozen number is changed anywhere. Written and committed BEFORE the final run whose output is
`join_qw4_a4.out`; no number in REPORT.md comes from an earlier run.

## D0. Process: the script ran before it was committed

The bed-test convention of HIW1 and HCR1 is that the code is committed before its first run. Here the script was
written, run three times while the two definitional defects D1 and D2 below were found, fixed, and then committed
together with this file, before the final run. The defect-finding runs produced no number that enters REPORT.md;
every printed number comes from the final `join_qw4_a4.out`. Recording it because it is a real departure from the
house convention, not because any result depends on it.

## D1. Frozen test T5 was defective as written (definitional; T5' added)

The frozen text (section 5) defined D as "the FRD1 AGCs found in L" and then asserted T5: D = F union {AGC 114905}
with F the nine `FRIDA` rows of `hiw1_table.csv`. In the first implementation D was built from the EIGHT GRADED
FRD1 objects while F was built from the nine HIW1 FRIDA rows, so T5 read FAIL: F contains two FRD1 objects that
are not in the sealed graded eight — AGC 103435 (FRD1 i = 30 deg, not graded) and AGC 198540 (i = 27 deg, not
graded).

The statement is true, and in the frozen sense, for the twelve-object FRD1 sample. It is now printed twice, and
T5 is NOT edited:

- **T5 as frozen, on the eight graded objects: FAIL** (D-F empty, F-D = {103435, 198540}).
- **T5' with the twelve: PASS** (|D_all| = 10, D_all \ F = {114905}, F \ D_all = empty).

Both lines are printed with the run. The structural conclusion of the lane is stated on T1-T4 and T5', and does
not depend on the eight/twelve choice: T3 already fixes H intersect D_all = empty, and T4 fixes
L \ (H union F) = {AGC 114905}. The pair count N = 0 is unaffected either way.

## D2. Frozen control K4 has no power at the frozen radius (K4' added)

The frozen K4 asked for 50,000 uniform draws in the HUD box at theta = 10 arcsec. The expected number of hits is
0.097, so the test cannot pass or fail: it is run and printed as **VACUOUS** (0 hits), not as a pass.

The operative control is **K4'**, the same estimator at theta = 600 arcsec, where the expectation per draw is
8.65e-4: 1,000,000 draws give 821 hits, ratio to the analytic value 0.9489 +- 0.0331 (4 sigma = 0.1325), PASS. The
draws are taken in the HUD box **padded by theta on every side**, so no HUD cap is clipped by the box edge and
the identity E[hits per draw] = N_hud pi theta^2 / A_padded is exact; the 10 arcsec value then follows from the
exact theta^2 scaling of the same estimator (1.82e-6 from the Monte Carlo rate against 1.94e-6 from the frozen
box density, S2's number). No S2 number is changed.

## D3. The velocity path is a named stub, and no velocity column is read at all

The frozen text allowed the E1 path when N >= 1. The implementation goes further: no velocity, width, mass or
residual column of any catalogue is parsed into any object or used in any computation in this lane, in any branch
(the loads are text reads of the pinned files; the loaders build rows from a named column list only, K5). If N >= 1
the run prints the hashed pairs,
states that E1 requires the HCR1 chain, and STOPS rather than scoring. With N = 0 the branch is never entered and
the run prints `velocity columns read: NONE`. So the task's "hash the matches before reading any velocity" is
satisfied by construction rather than by ordering, and the reason no FRIDA-leg number is recomputed here is that
HCR1 already scored those rows on its own chain (cited in REPORT.md as record content, not recomputed).

## D4. The RAW10 cross-check skips non-AGC names

`raw10_table.csv` has 14 SPARC rows whose `name` is not an AGC number (e.g. D631-7). The RAW10 loader skips them
and reports them as a separate count. RAW10 enters this lane only as a cross-check print (is any sealed object in
RAW10's 91 hud rows: no), never as a frozen test, so nothing depends on the count.

## D5. The frozen twin M4 is ill-posed (a control, not a content twin)

The frozen M4 asks that a 0 arcsec radius "lose M3's exact-duplicate pair". Under the frozen match rule
(s <= theta_match, section 4) an exact 0.000 arcsec duplicate has s = 0.0 and therefore satisfies s <= 0: it
cannot be lost. The frozen sentence is self-contradictory, and a twin whose planted content cannot be removed by
the operation it names is not a twin. M4 is therefore implemented and reported as a **control**: 0 pairs on the
real catalogues at theta = 0 (measured 0) and the radius inclusive at equality (measured: the exact duplicate, and
only it, survives at theta = 0). The mutate run's verdict counts the three content twins M1-M3 and prints M4's
control reading separately; its exit code still requires M4's control to read as stated. No join number and no
word depends on M4.

## D6. Nothing else changed

For the avoidance of doubt, the following are exactly as frozen: theta_match 10.000 arcsec and its beam/astrometry
justification; the sensitivity grid 1, 3, 10, 30, 60, 210 arcsec; k = 10 with 5 and 20 as sensitivities; the two
density estimators; P(0) = exp(-E); S1-S4; the P-arm; T1-T4; the hash strings and the EMPTY constant; E1a/E1b and
N_min = 46; the three words and their conditions; K1, K2, K3, K5, K6, K7; twins M1-M4. The pinned sha256 values in
section 2 are the values the run checks.

qwen_4_push wave 2026-12-11; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no
gate word.
