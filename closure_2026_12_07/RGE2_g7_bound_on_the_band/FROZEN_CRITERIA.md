# RGE2 FROZEN CRITERIA: scorecard row 40, RGE1's G7 bound re-graded on the right column

2026-12-07. Committed alone, before any script of this lane exists and before any number RGE1 did not already print.
Never edited; an amendment is a new dated file. Ranked first among new lanes by CLX1 (`closure_2026_12_07/
CLX1_closure_ledger/README.md`, section N1; STEP_MAP step 24). It adopts nothing, relabels nothing and changes no gate
or scorecard word: the words below are this lane's, for the owner to place. Footings canonical (a0 9.3603e-11 m/s^2)
and alt (a0 1.1312e-10 m/s^2), side by side, never pooled. Cold dark energy is a gravitating field component, never a
particle. Kappa = 1/2 and the share 5.41 are FITTED. No outcome here says the data favour the framework or the
standard model.

## 0. What is already seen (this lane is NOT blind)

RGE1 (`closure_2026_11_29/RGE1_euclid_lens_rows_adopted_rule`, criteria dad9ec1087, result 56576eccda) printed, and I
have read, all of the following before writing this file:

- **The defect.** RGE1's frozen G7 bound (its criteria section 4; `rge1_run.py` lines 288-309) recomputed LNJ1's class
  "above the band" from the column `logM_law_can` / `logM_law_alt` of EUC20's LNJ1 rerun
  (`closure_2026_11_14/EUC20_mask_mass_grade_b_reread/runs/lnj1/primary/lnj1_per_lens.csv`). That column is the law
  on the stars at 1 x M_star. LNJ1's band (`lnj1.py`, `evaluate`: `above = Mo > lawhi`, `lawhi = m_law(Ms * 10**0.25)`)
  is the law at 10^0.25 = 1.778 x M_star. RGE1's own column check failed (`column check FAILS`), and its code printed
  BOUND: COULD CHANGE THE READING on 1,271 / 1,290 / 1,254 (canonical adopted / Mm / Mp) and 1,124 / 1,138 / 1,100
  (alt) spurious class changes, largest move of f(s >= 1) - f(s < 1) 0.0383 / 0.0949. RGE1's row 40 therefore reads
  ROW READING OPEN.
- **RGE1's post hoc numbers** (`rge1_posthoc.out`, sets no label). Band rebuilt through EUC1's engine reproduces
  6,173 / 6,173 above_band flags per footing. Adopted / Mm / Mp: class changes 11 / 7 / 17 (canonical), 9 / 5 / 13
  (alt); fraction above the band below v* 0.0582 -> 0.0564 / 0.0570 / 0.0554 (canonical), 0.0515 -> 0.0501 / 0.0507 /
  0.0494 (alt); above v* unchanged 0.0463 / 0.0000 (fast lenses not re-read); band moves median +0.0022 / +0.0018 dex.
- **LNJ1's committed gate statistics on the corrected mass** (EUC20's `runs/lnj1/primary/lnj1.json`, configs.primary.
  main): canonical N above / below 108 / 6,065, dfrac_at1 d -0.0119 [-0.0485, +0.0309], break not real (df_lo 0.0),
  raw word NO SWITCH; alt 22 / 6,151, d -0.0515 [-0.0574, -0.0460], break not real, NO SWITCH. EUC20's word for LNJ1:
  NO SWITCH, FRAGILE / NO SWITCH, FRAGILE.
- RGE1's other row 40 gates: G4 (EUC17 R2, W_B) READING UNCHANGED, ROBUST on both; G5 (EUC20 G1, 1.3 to 1.7") READING
  UNCHANGED, ROBUST on both; G6 a reading with no word. RGE2 does not re-run them; it takes their committed labels.

So the bound's outcome on the right column can be read off RGE1's post hoc lines. What this lane adds is a frozen
word built on the right column, a wrong twin that must reproduce the defect, LNJ1's own gate statistic re-run on the
adopted flags (G7b, never printed before), and a Lean certificate.

## 1. The band, the layout and the bound (G7, RGE1's thresholds unchanged)

- **Sample and membership.** The 6,173 lenses of EUC20's `lnj1_per_lens.csv`, in file order. A lens is slow if
  `s_model_can` (canonical) / `s_model_alt` (alt) < 1, fast otherwise (108 / 22 fast). Membership is not re-solved.
- **The band (the fix).** For each lens, law S on the stars at 10^0.25 x M_star (`log_Mstar_common`, its z_l, its
  theta_E through EUC1's cosmology) through EUC1's engine (`E.build(...).M2D(10**0.25, a0, "S")`), LNJ1's a0 per footing.
  In law mode this must reproduce every above_band flag of the file (KA1). The column `logM_law_*` is not read by
  the primary route.
- **The adopted layout.** RGE1's `rge1_layout.py`, imported read-only, unedited: in adopted mode the slow lenses' band
  gains M_b P[D](R_E / r_M), M_b the layout's baryon mass at the band (10^0.25 x M_star, plus the bracket shift),
  exactly as RGE1's post hoc and its graded gates build it. Fast lenses keep their committed flag (RGE1's frozen
  scope: "for every slow lens"). Brackets: Mm / Mp (layout mass -0.3 / +0.3 dex), as RGE1's section 3.
- **Statistic.** move(mode) = [f_above_new - f_below_new] - [f_above_old - f_below_old], f the fraction above the
  band among fast (above v*) and slow (below v*) lenses. M = max over adopted, Mm, Mp of |move|.
- **Word, per footing (RGE1's threshold, unchanged):** **BOUND: CANNOT CHANGE THE READING** if every known answer of
  section 3 passes and (no lens changes class in any of the three modes, or M <= 0.02); otherwise **BOUND: COULD
  CHANGE THE READING**. If a known answer fails: **NOT EVALUABLE**, no word. RGE1's text said "by more than 0.02 in the
  direction of the 0.10 line" and its code took |move|; this lane uses |move| (the stricter of the two) and prints the
  signed move beside it.
- **Reported, no word:** the signed move; the fast lenses re-read on RGE1's fast branch (reference layout at every
  radius, share X as XJ1 codes it), giving the fraction above the band above v* under that branch.

## 2. G7b: LNJ1's own gate on the adopted flags (a re-grade, word)

LNJ1's statistic functions (`step_fit`, `break_fit`, `frac_ci`, `dfrac_at1`, `joint_line`, and the raw-word block of
`evaluate`, with SEED 20261113, NBOOT 400, NMIN 20) are copied verbatim into this lane's script (lnj1.py runs its whole
lane on import, so it is not imported). Inputs: x = log10 s_model, y = the above-band flags. The joint residual
interval above v* (`resid.above`), which the adopted slow-lens band does not touch, is taken from the committed
`lnj1.json`. For adopted, Mm and Mp, the raw word is recomputed (NO SWITCH if no real break, N(s<1) and N(s>=1) >= 20 and
dfrac_at1 hi < 0.10; LNJ1's other branches as coded).

Label per footing: **READING UNCHANGED** if the adopted word equals the committed raw word (NO SWITCH), else **READING
CHANGED**; then **ROBUST** if Mm and Mp give the adopted word, else **FRAGILE**. If KA3 fails: NOT EVALUABLE.

## 3. Known answers (each must pass, or the words they cover print nothing)

- **KA1 band.** Law mode: the rebuilt band reproduces 6,173 / 6,173 above_band flags per footing. (Covers G7, G7b.)
- **KA2 wrong twin reproduces the defect.** The twin route reads the column `logM_law_*` as the band (RGE1's frozen
  code, copied). It must fail the column check and reproduce RGE1's printed class changes exactly (1,271 / 1,290 /
  1,254 canonical; 1,124 / 1,138 / 1,100 alt) and its largest moves 0.0383 / 0.0949 within 5e-5, and its word must be
  BOUND: COULD CHANGE THE READING on both footings. (Covers G7.) This uses RGE1's own tables (`RL.tables`), rebuilt.
- **KA3 LNJ1 replica.** On the committed flags the copied functions reproduce `lnj1.json`'s primary dfrac_at1 d, lo,
  hi within 1e-12, frac_above_band below / above (f, lo, hi) within 1e-12, break real = False and the raw word NO
  SWITCH, per footing. (Covers G7b.)
- **KA4 null.** Adopted mode with the layout term multiplied by zero (law mode through the adopted path): 0 class
  changes, move 0 exactly. (Covers G7.)
- **KA5 hand check.** For 12 slow lenses per footing (every 500th slow lens in file order), the adopted-minus-law band
  mass equals M_b x RL.projector(D, u, r_max / r_M) by a direct call of RGE1's layout D (no table), within 1e-4 of the
  law band mass, and that band mass in SI (kg) is recomputed from M2D x MSUN by an independent conversion of
  log_Mstar_common within 1e-9 relative. (Covers G7.)

## 4. MUTATE (must flip the word)

`--mutate`: the primary route reads the old column `logM_law_*` as the band (the defect restored). The run must print
BOUND: COULD CHANGE THE READING on both footings, the row reading ROW READING OPEN, and exit 1. If the twin's word
does not flip from the primary's, the lane is NOT EVALUABLE.

## 5. Row 40 reading (this lane's words, RGE1's row rule)

Row 40's gates are G4, G5 (RGE1's committed labels, READING UNCHANGED, ROBUST on both), G6 (no word), G7 (this lane)
and G7b (this lane). Per footing:

- **ROW READING CHANGED UNDER THE ADOPTED RULE** if G7b reads READING CHANGED;
- else **ROW READING UNCHANGED UNDER THE ADOPTED RULE** if G7 reads BOUND: CANNOT CHANGE THE READING;
- else **ROW READING OPEN**.

FRAGILE is added if G7b is FRAGILE or if LNJ1's committed word carries FRAGILE (EUC20: it does, on both footings, by
LNJ1's own brackets; that fragility is inherited, not produced by the layout). The row reading is not a scorecard
word; SWA1's draft word for row 40 (DEPENDS ON AN UNTESTED ASSUMPTION) is not changed by this lane.

## 6. By-hand expectations (before any new number)

- G7: from RGE1's post hoc lines, M = max(|+0.0018|, |+0.0012|, |+0.0028|) = 0.0028 canonical, 0.0021 alt, against
  0.02: **BOUND: CANNOT CHANGE THE READING** on both (P ~ 0.97; the only risk is that a known answer fails).
- G7b: canonical dfrac_at1 d moves from -0.0119 by about +0.0018 to about -0.0101; the bootstrap hi from +0.0309 to
  about +0.033, far under 0.10; a step fit cannot find a real break (df_lo >= 0.20) from 11 class changes. Alt: hi
  about -0.045. **NO SWITCH, READING UNCHANGED, ROBUST** on both (P ~ 0.95).
- Row 40: **ROW READING UNCHANGED UNDER THE ADOPTED RULE, FRAGILE** (inherited from LNJ1) on both footings (P ~ 0.9).
- Twin: reproduces 1,271 / 1,124 and COULD CHANGE (P ~ 0.98; it is RGE1's code).

## 7. Lean

`RGE2.lean`: `decide` / `norm_num` on the printed numbers against the lines, as scaled integers (units of 1e-4): M
canonical and alt <= 200; G7b hi (in 1e-4) < 1000; N above and below >= 20; class changes as printed; plus the
algebra that |move| <= 0.02 on both sides with f in [0, 1]. `RGE2_MUTATE.lean`: the same statements on the twin's
printed numbers (0.0383, 0.0949): must fail to compile (exit 1).

## 8. Compute and files

`nice -n 15 python3 -I -B`, one process, no downloads; RGE1's table cache rebuilt (about 80 s) and not committed.
Inputs read-only: RGE1's `rge1_layout.py`, EUC1's engine and frozen-hash catalogue, EUC20's LNJ1 per-lens file and
`lnj1.json`, LNJ1's `lnj1.py` (functions copied, not imported). Scripts and outputs in this folder only. No home
paths, user names or e-mail addresses in any file.
