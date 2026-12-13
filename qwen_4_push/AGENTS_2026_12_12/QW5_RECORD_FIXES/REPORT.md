# QW5_RECORD_FIXES — REPORT

Lane `qwen_4_push/AGENTS_2026_12_12/QW5_RECORD_FIXES`, wave 2026-12-12.
Information only: applies no correction, edits no record file, adopts nothing, changes no gate
word. kappa = 1/2, 5.41 and L* FITTED; canonical a0 = 9.3603e-11 and alt a0 = 1.1312e-10
m/s^2, never pooled.

## 0. Word

**DOSSIER DELIVERED** — 16 roster items, **15 VERIFIED + 1 CONTRADICTED, 0 FAILED**.
Every item was checked against the lane file that reported it, the words; every number either
appears verbatim in a cited file or was recomputed here. The one CONTRADICTED item (R14) is a
lane departure whose own text is wrong; the dossier reports it and proposes **declining** it.
Nothing is applied.

| gate | reading |
|---|---|
| items on the roster | 16 (frozen in `FROZEN_CRITERIA.md`) |
| VERIFIED | 15 |
| CONTRADICTED | 1 (R14, `QW5_P_ELIM` D5) |
| UNVERIFIED / FAILED | 0 |
| proposed diffs | 19 (16 items; R5, R13, R15 carry two each) |
| items whose gate-word field is not `none` | 0 |
| twins failing on content | 5 / 5 |
| controls passing | 3 / 3 |
| V6 completeness | PASS (16 table rows, 16 headings, no duplicate) |
| physics re-derivations | 2 / 2 (the shell-term energy/Lagrangian sign; the `F[C,Q]` EL sign) |

## 1. What this lane did

1. Located **every** `qwen_4_push/AGENTS_2026_12_12/QW5_*/DEPARTURES.md` (47 files) and every
   `QW5_*/SOURCES.md` (43); read the departure headings of all 47 and the full text of the
   departures that carry record-level or criteria-level content (about twenty).
2. Froze a 16-item roster and six verification rules in `FROZEN_CRITERIA.md`, committed alone
   before any script or number existed in the folder.
3. Built `scripts/build_items.py`, which extracts every quote **verbatim** from its source file
   (by line number or marker slice) into `corrections_items.json`; `scripts/build_dossier.py`,
   which renders `CORRECTIONS_2026_12_12.md`; and `scripts/check_corrections.py`, which re-reads
   the source files **independently** and applies V1-V6 plus two physics re-derivations.
4. Ran the checker, rebuilt the dossier with the checker's status column, and re-ran the checker
   on the final file (both runs are captured; both PASS).
5. Generated five twins (each must fail on content) and three controls (each must pass); all
   eight behave as frozen.

The dossier is `CORRECTIONS_2026_12_12.md`: a summary table, then one entry per item with the
exact locations, the record text verbatim, the issue with numbers, the numbers recomputed here,
the proposed diff **as text (not applied)**, the gate-word field, and the verification line.

## 2. The items, and what each one is

The six required families are covered, plus ten more:

- **R1** G0b's frozen row carries two unequal clauses: `D_3 >= 1` needs `C_law(R_3) = 8.9683 M_b`
  (can) / `9.8998` (alt) inside `R_3`, the share clause needs `5.41 M_b`; the ratio is exactly
  `C_law/share = 1.657726 / 1.829908`, i.e. `A5 = 0.603236 / 0.546476 < 1`. The paired text
  exists only in `QW5_GATE_PATHS`'s row table, and its `record file` citation points at a
  decision file that contains neither clause.
- **R2** `CLOSURE_SHEET` states one direction of parent aggregation and uses another: the tally
  counts parents via their carried sub-rows (`10/5/2` literal, `10/4/2/1` adopted) and leaves
  `G11b`, `G13b-d` out. Three rows (G10, G11, G13) depend on the unstated half.
- **R3** `THEORY.md`'s printed shell bracket is the **energy** of `L = V²/2 + (1+λ)/X`, not the
  Lagrangian: the law and the energy agree with each other, and both require the opposite sign
  on the potential. Re-derived numerically (energy drift `4.47e-13` relative; the bracket read
  as `L` has EL residual `3.125477` against the predicted `2c/X² = 3.125477`).
- **R4** `QW5_G11A_WITNESS` prints `C_law/M_b` at `R_fold` as `0.104806 / 2.356269` against its
  own JSON's `0.10619842087960041 / 2.358562786957955` (`1.3%` can). The printed value is a
  stale constant in `scripts/qw5gw_common.py`, not a second measurement. Its own alt side-claim
  (`0.08%`) recomputes to `0.097%` — a side-claim CONTRADICTED beside the verified main claim.
- **R5** `ARA7`'s prose range `-0.001 .. +0.119` is the alt maximum (`+0.1192`); the canonical max
  is `+0.0839`. Both below the floors. The G2 row grades at `L* 24 pc` while the adopted screen is
  `L* = 25 pc` (25/24 = 1.041667), adverse to form B and word-neutral.
- **R6** LENS K4(v) canonical 30 kpc: REPORT `8.680050e-11 / 1.55649834e8` vs every committed
  capture's `4.910690e-11 / 88058024.422708`; a uniform `1.7675826` rescale, REPORT-only.
- **R7** O2's frozen weak-gradient identity is FALSE on the free inner face: the IBP carries
  `∫_{S_a} u φ n_j dS`, the natural Neumann term of `QW4_S14B_DOMAIN` C6. Withdrawn as stated.
- **R8** A4's `eta = 10` zeros are REAL: a certified zero at
  `s-hat* = 29996602832224953/500000000000000000 = 0.059993205664449906`, `|Delta|/median =
  1.61e-16`, `sigma_min = 1.11e-17`. Corrects `QW5_J_DERIVE`'s float-artifact reading; A4's word
  untouched.
- **R9** the record's published l = 0 equations differ by a factor 3 (`-theta/3 + Phi'` vs
  `-theta - Psi'`; ratios 3.18 / 3.80 / 6.54, growing with the line), carried in
  `qw4_boltz_rhs.py` lines 15 and 240-241. Record-level, not a switch parameter.
- **R10** the "tangential contact" reading was wrong: `alpha = 1.000`, `R² = 1.000`,
  `dV = -8.08e-3` = 1.96% of the shell velocity — a generic fold.
- **R11** node-centred convergence REFUTED: node/cell/edge `347.96/244.96/210.18` (`max/min
  1.66`), LOO spreads 1464%/33%; only the edge family converges (`210.1824 ± 0.2422` /
  `242.2951 ± 0.2792`).
- **R12** frozen `R2` allowed 4 clauses, the proved bundle has 6; frozen `N5`'s `1e-6` E4 line
  fails at `44.8`, falling to `4.92` at `n = 16000` (order 0.795) — a discretization residual.
- **R13** `QW5_CERT_MOTION`'s printed carrier term `+2 C_u/u` is the s-form's sign flipped in
  transcription; the refined u-form is `-2 C_u/u` (`12 B u` vs `0` on the cubic family).
- **R14** **CONTRADICTED.** `QW5_P_ELIM` D5's claim that `THEORY.md`'s `F[C,Q]` has the wrong EL
  sign is false: the EL is `C_xx - 2 C_x/x = -eta² x² W'(p)`, exactly the printed radial
  equation (finite-difference check: `eta² x² EL = -(A + eta² x² W')` to `4.7e-11`; the lane's
  `+` reading misses by `2A`). The dossier proposes DECLINING the patch.
- **R15** the frozen CMB `L1(b)` line is miscalibrated (CAMB's own mean `D_l(2..10)` is `8.42x`
  the line, `917` vs `109` muK²) and `L1(c)` is ill-posed at the frozen `k` (`eta_hc = 1000/333`
  Mpc vs `eta_rec = 280.2` Mpc). Both graded NO VERDICT, printed as frozen.
- **R16** there is no 2400-shell device surface at `log M_b = 10.75`; the grid is `9 / 10.45 /
  11.5` and the benchmark is a bilinear interpolation with a `3.1e-4` absolute floor.

## 3. Gate words

No item moves a gate word; every entry's field reads `moves a gate word: none`. Two flags:

- **R1** is the only item adjacent to a word: G0b's `D_3 >= 1` letter is conservation-impossible
  before the action question. The word moves only if the OWNER re-reads the target
  (`QW5_PACKAGE` I10), which this dossier does not take. Flagged as an owner decision, not a
  correction.
- **R9**'s text patch is a comment; a CODE change to the l=0 equations would change CMB numbers
  (C1, L3, l_peak) and feed G14's fit. That is a physics decision outside this dossier, and it is
  not a gate-word change in the dossier's sense. Flagged.

## 4. First kill, and what the first run got wrong

No kill ladder was frozen for this lane (it measures document agreement, not physics). The
honest first-run report: the checker's first pass read **12 of 16** items PASS; R3, R5, R8 and
R14 failed V3. The causes were **the dossier's**, not the sources': R3 and R14 did not quote the
line carrying the number they cited, and R5 and R8 pointed two tokens at files that print the
number at coarser precision or not at all. The fix was to quote more (R3 lines 13-15, R14 lines
54-61) and to re-point two tokens (`QW5_DIFF_TRIAGE/corrections_results.json`;
`sigma_min` inside the same quote) — no threshold, tolerance or rule was loosened. The final run
is captured in `check_final.out`; the first-pass capture was overwritten by a later re-run of the
same command name and is not claimed as a separate artefact (the 12/16 reading is recorded here).

## 5. What could not be verified

- **`QW5_TWO_LENGTH` D6** (two committed `g_ext` values, `r_e` 6.84313 vs 7.07401 kAU): the
  `1.778e-10 m/s²` figure is **not** in the cited `rebuild_2026_10_22/AX1_action_for_law/v3s/README.md`
  (nor anywhere in the record files checked), so the item could not be verified against the file
  that would carry it. It is reported here and **not** carried into the dossier's roster (which
  was frozen before this check); the owner should treat it as unverified until the field value
  is sourced.
- **`QW5_Q2NEG` D5** ("the record's 12 shell edges"): `astra_63_push/compensated.json` has six
  edges `[0.12, 0.2, 0.3, 0.42, 0.6, 0.8]`. The "12" is a criteria-side description; no record
  file is wrong. Not carried as a record correction.
- **Four lanes have no `SOURCES.md`**: `QW5_VERIFY_NUM`, `QW5_J_FORM`, `QW5_G2_PATH`,
  `QW5_S14B_TRACE`. Their items were verified against their `DEPARTURES.md`/`REPORT.md` and the
  cited record files directly; the absence is recorded in `SOURCES.md` §4.
- The dossier verifies **document agreement and arithmetic**, not the physics behind any lane's
  word. `VERIFIED` does not mean the record is right; it means the quoted text and the numbers
  are, and the proposed diff is textually exact.

## 6. Honest limits of the checker

- V3 checks the numbers **declared** in the roster; it cannot prove that no other number in the
  dossier is wrong. Each item's declared numbers are the ones its claim turns on.
- V2 is a byte-for-byte substring check; a quote re-typeset by a later editor of the source will
  fail (correctly) and must be re-extracted, never hand-edited.
- The two physics checks are sign checks (RK4 energy/EL residual; finite-difference EL). They do
  not re-certify any lane's result, and they are the only numbers this lane produced.

## 7. Remaining open steps (named)

1. The OWNER's patch pass: apply or decline each of the 19 proposed diffs. The dossier applies
   none.
2. The three owner decisions the dossier does not take: G0b's target re-read (R1), the
   aggregation convention (R2), and the l=0/l=1 reconciliation (R9).
3. `QW5_TWO_LENGTH` D6's `g_ext` value needs a record source before it can enter a roster.
4. A direct 2400-shell S-cos run at `log M_b = 10.75` (R16) if the benchmark is to stop being an
   interpolation.
5. R14's decline should be recorded wherever `QW5_P_ELIM` D5 is cited as a finding for the owner
   (the wave-5 status row repeats it).

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
