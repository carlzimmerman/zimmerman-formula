# DRV1 addendum A12: frozen criteria (BHS1 A3 on S18, a footing-label erratum, two DeepSeek handoffs)

Carl's decision (2026-12-10). Written and committed alone before any patch, rerun, build or note. Information only:
adopts nothing, changes no gate word. kappa = 1/2, X = 5.41 and L* stay FITTED. Footings never pooled. A9's status
words (`FROZEN_CRITERIA_A9.md` section 1) unchanged; counts before A12: 26 PROVED, 1 PROVED-DISCRETE,
1 COMPLETE-WITH-NUMERICS, 2 POSTULATE, 1 FITTED, 3 OPEN over 34 rows (4 OPEN with S18).

## 1. BHS1 A3 (origin c90c06371d, criteria 9e13ea2544; `BHS1_A3_S18_PATCH.md`)

Apply the S18 text as written. Grade S18 by A9: its reduction is still a sympy step with no named postulate, so the
predicted word is OPEN (unchanged); a different word only if the patch supplies a Lean derivation of the reduction.
Check every P14 / S12b / S12d text in SPINE.md and RESULT.md that cites A2's weak free-radius shells: if A3 restricts
them to gamma_L = 0, the text is corrected to say so (a reason changes, not a word). P14 stays POSTULATE (Carl's
decision 2026-12-10, f454a9faaf).

## 2. Footing-label erratum in `drv1_a1_regress.py`

The record: canonical (rho = Omega_L rho_crit) a0 = 9.360324825027975e-11, alt (rho = rho_crit)
a0 = 1.1312035414413022e-10 m s^-2 (`drv1_regress.py` line 63, PD1). If `drv1_a1_regress.py` holds them swapped, fix
it forward (no history rewrite) as `drv1_a1_regress.py` with an erratum comment, rerun to a new output
`drv1_a1_regress_erratum.out` (the old output stays), and diff: PASS line every check, numbers unchanged apart from
the footing labels (a check whose number depends on a0 may move only by the label exchange). Grep every
`drv1_*.py` for the two constants and for any other footing dictionary; report each file checked.

## 3. DeepSeek ENTROPY1 (`deepseek_push/AGENTS_2026_12_10/ENTROPY1/`, untrusted)

Read, never run its shell script. Rebuild its Lean myself into a scratch build directory (FPC1 compiled from the
committed `closure_2026_12_10/FPC1_first_principles_chain/FPC1.lean`), with LEAN_NUM_THREADS=2: pass = exit 0, 35
theorems, every `#print axioms` line exactly [propext, Classical.choice, Quot.sound], no sorry, its M1 mutant fails
and its control builds. Run its Python with `python3 -I` from a scratch copy: pass = exit 0 and a NOT DERIVED
verdict line, MUTATE and MUTATE_PI exit 1. If all pass: a no-go note beside the kappa postulate row (DRV1's P6;
ENTROPY1's "P2" is FPC1's numbering), status word unchanged. If any fails: say what fails, no note.

## 4. DeepSeek JOINTS J3 (same folder, untrusted)

Read J3's audit against DRV1's S12d(f) text and A8's lattice functional. A note only if it changes a reason or
exposes a gap; otherwise "no change", stated.

## 5. Not taken

From DeepSeek's FINISH / CLOSURE notes: the G13a flip to PASSES and the 11/4/2 card (VG13 0fd650223c: card stays
10/4/2/1), and DIAL1's 16/3 CMB pass (a footing recalibration only Carl can decide; XKP1 stands).

## 6. Hygiene

Explicit-path commits, lane-limited replay, personal-string check, peak RSS <= 6 GB, no lakefile commit, no Carl quotes,
DeepSeek and BHS1 files read-only, verdict first.
