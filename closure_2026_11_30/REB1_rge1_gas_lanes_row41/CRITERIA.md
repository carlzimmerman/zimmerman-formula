# REB1 CRITERIA: the checks RGE1 left unrun (gas lanes of row 41 re-run, EUC18's F1a bracket, membership above v* re-solved with the boost)

2026-11-30. Committed alone (with CRITERIA_SHA256.txt) before any script or number of this lane. Never edited; an
amendment is a new dated file (AMENDMENTS.md). TEST lane, not blind: every committed reading quoted below was read
first. It adopts nothing, relabels nothing and changes no scorecard word; the words below are this lane's. Rule 6
stays ADOPTED (the law unscaled inside the third caustic R_3, k = 3, XJ1's exact junction outside; a rule, not a
derivation). Footings canonical a0 = 9.3603e-11 / alt 1.1312e-10 m/s^2 for the layout (the law part keeps each lane's
own a0, alt 1.132e-10, as RGE1 did), side by side, never pooled. Cold dark energy is a gravitating field component,
never a particle. Kappa = 1/2 and the share 5.41 are FITTED. No outcome here says the data favour the framework or
the standard model; a hold is reported as plainly as a fail.

## 0. Source of the task

`CLAUDE_HANDOFF_RULE6_2026-11-29.md:38-39`: "RGE1: the gas lanes behind row 41 (ESZ1, EXR1, EXR2) were bounded, not
re-run; EUC18's F1a bracket; membership above v* was not re-solved with the boost." RGE1's own statements:
`closure_2026_11_29/RGE1_euclid_lens_rows_adopted_rule/FROZEN_CRITERIA.md:57` (G8 "not re-run (section 4)"), `:75`
("EUC18's F1a is not run (it moved no word)"), `:34` ("Membership is not re-solved with the boost"), `:88-98` (G8's
bound); `RESULT.md:114` and `:121-122` (limits).

## 1. The layout (unchanged from RGE1)

The adopted layout is RGE1's, through RGE1's library `rge1_layout.py` imported read-only (XJ1's `profile_E`, D = M3 -
Mph, the projector, the tables Q (P[D]/u^2 to 10^6 kpc) and R (log10 of the reference's projection), `interp3`,
`install`). Slow lens: form mass = the lane's own law-S mass + M_b D(r / r_M). Fast lens (above v*): the lane's
baryons Newtonian + M_b times the reference cold mass C_ref (XJ1's share X = 59.5 M_b, constant beyond r_ta), as RGE1
`RESULT.md:115-117` records. The table cache is rebuilt in this folder and not committed.

## 2. Part A: the gas lanes of row 41 re-run under the adopted layout

**What changes.** Each gas lane solves, per wide lens, the gas a law-S body needs so that stars + gas give the
lensing mass inside R_E, and then the hydrostatic pressure of that gas in the total field. Under the adopted layout
both steps take the form's mass: (i) the solve adds M_b P[D](R_E / r_M) (slow) or uses the Newtonian baryons plus
M_b P[C_ref] (fast), with **M_b = B_star M_star + M_gas** (the lane's star factor times its stars, plus the gas body's
mass inside its cut-off, the r^-2 amplitude for G2); (ii) the field in the pressure integral is g_lawS(g_N) +
G M_b D(r / r_M) / r^2 (slow) or g_N + G M_b C_ref(r / r_M) / r^2 (fast). D and C_ref are evaluated per lens from
`RL.layout` / `RL.reference` at log10 M_b and z_l. Point baryons beyond R_3 (RGE1's convention, `RESULT.md:118`); the
gas body reaches 300 to 500 kpc, so this is a limit and is reported.

**Route (no rebuild of any lane).** The lanes' own functions are imported read-only and only the body is replaced:
- **ESZ1 / EUC21 (Compton-y).** `esz1.py`'s `Model`, `gas_body`, `pressure`, `engines` (EUC4's `GasEngine`, EUC8's
  `Lens2`), `solve_gas`, `fam_word`, `lane_word` (`esz1.py:196-265`). The adopted engines are subclasses of
  `GasEngine` / `Lens2` whose `M2D` carries step (i); `Model.run` (`esz1.py:210-221`) is re-stated with step (ii)
  added and nothing else changed. The wide lenses are the committed valid W lenses (`is_W == 1` of the lane's per-lens
  file: ESZ1 `esz1_per_lens.csv`, EUC21 `runs/primary/esz1_per_lens.csv`; 237 each), in that order. **The
  measurement is not re-made**: the stacks (primary and each bracket: N, mean, sigma) are read from the lane's
  committed results file (ESZ1 `esz1_results.json`; EUC21 `runs/primary/esz1_results.json`), because the measurement
  does not use the form's mass (EUC21's check H4, `EUC21 RESULT.md:76`) and the Compton-y maps are not on this disk.
  Each bracket's lens set is the lane's: finite primary value (primary, 1.5' and 3.0' apertures), finite CIB value
  (CIB-deprojected map), grade A with finite primary value, z_l <= 0.6 with finite primary value; KA-G1 checks that
  these sets give the committed predictions.
  - **ESZ1** at the catalogue stellar mass (its committed convention) and **EUC21** at the in-mask mass (EUC21's
    loader correction, `euc21_run.py:39-57`: lm - log10 f, masks of EUC17 and EUC19, scale 1.0). Both graded.
- **EXR1 (eRASS1 0.2-2.3 keV).** `exr1.py`'s `Apec`, `Resp`, `Lensresp`, `em_weights`, `sigma_mm` (data from
  `_external_data/exr1_erass1`: AtomDB 3.1.3 tables, the TM0 ARF / RMF of `srcprod_180135_00004/x`, N_HI from
  `fetch/nh_table.csv`); `body` (`exr1.py:155-165`) re-stated with steps (i) and (ii); the prediction loop
  (`exr1.py:316-330`: SETS, RIN, `pred_of`) re-stated unchanged. The tested lenses are the 263 of
  `exr1_arrays.npz` (`ids`). The per-lens prediction arrays are written into a copy of `exr1_arrays.npz` in this
  folder (measurement arrays untouched) and **EXR1's reading A1 is computed by `exr1_a1.py` itself**, executed
  read-only with its `HERE` pointed at that folder (a copy of EXR1's committed `exr1_results.json` beside it for its
  frozen checks). Graded: reading A1 (`exr1_a1.py:23-25` word rule; the scorecard's "post hoc EXCLUDED"); reading R
  reported. EXR1 is graded at its committed catalogue mass; the in-mask version is reported, no word.
- **EXR2 (eRASS1 upper-limit service, 0.6-2.3 keV).** `exr2.py` is executed in full (its own data, cache and
  pyatomdb), with `EXR2_AMEND=A1`, its writes redirected into this folder, `Cusp.solve` (`exr2.py:100-107`) replaced by
  the adopted version, and, in every mode other than law, **one exact substitution that must match once**:
  `need = ["K1", "K2", "K3", "K4", "K6"] + ([] if MUT else ["K5"])` -> `need = ["K1", "K2", "K3", "K4", "K6"]`
  (`exr2.py:243`; K5 asserts ESZ1's law-mode gas numbers and must fail under any other layout, the same reason
  EUC21 dropped K6 / K7, `EUC21 FROZEN_CRITERIA.md:26-28`). Graded at the catalogue mass (reading A1, its lane word
  rule `exr2.py:125-130`); in-mask (EUC21's loader wrap) reported, no word. If EXR2 cannot run on this disk, it falls
  back to the EXR1-style route (its functions imported, measurement read from `exr2_a1_results.json` and
  `exr2_a1_per_lens.csv`), and that is recorded as an amendment before any graded number.
- **Part C** of each lane (wide lenses against controls matched on stellar mass) does not use the form's mass and is
  not re-run (RGE1 `FROZEN_CRITERIA.md:97-98`).

**Words (each lane's own rule, law S, least-demanding setting: source at infinity, stars +0.10 dex).**
- ESZ1, EUC21 (`esz1.py:257-265`; `EUC21 FROZEN_CRITERIA.md:33-38`): family words B30, B100, G2 (NO POWER if least
  prediction < 3 sigma; EXCLUDED if measured + 2 sigma < least prediction; else ALLOWED); lane word Y1 HOT GAS DOES
  NOT SUPPLY THE WIDE LENSES / ONLY A CUSP IS LEFT / HOT GAS NOT EXCLUDED / NO VERDICT, with checks taken as passed
  (the measurement's checks are the committed ones). Committed: ONLY A CUSP IS LEFT / ONLY A CUSP IS LEFT for both.
- EXR1 reading A1 (`exr1_a1.py:23-25`): EXCLUDED / ALLOWED / NO POWER. Committed (post hoc A1): EXCLUDED / EXCLUDED.
- EXR2 reading A1 (`exr2.py:122-130`): CUSP EXCLUDED / CUSP EXCLUDED UNLESS METAL-FREE / CUSP NOT EXCLUDED / NO
  VERDICT. Committed: CUSP EXCLUDED / CUSP EXCLUDED.

**Brackets per lane:** the lane's own (ESZ1 / EUC21: CIB-deprojected map, 1.5' and 3.0' apertures, grade A only,
z_l <= 0.6 only; EXR1 A1: the eight of `exr1_a1.py:63`; EXR2: the six of `exr2.py:264-266`), plus **Mm / Mp** (the
layout's M_b lower / higher by 0.3 dex, RGE1's bracket, `FROZEN_CRITERIA.md:70-72`). Membership for Part A is
RGE1's (EUC20's LNJ1 file, `RGE1 FROZEN_CRITERIA.md:32-34`); Part C below re-solves it.

**Labels per lane and footing:** READING UNCHANGED or READING CHANGED (adopted primary word against the committed
word); FRAGILE if any bracket's word differs from the adopted primary word, else ROBUST. A lane whose known answer
fails prints NOT EVALUABLE and no label. **Row 41 (Part A):** ROW 41 READING UNCHANGED UNDER THE ADOPTED RULE if every
graded lane and footing is READING UNCHANGED; ROW 41 READING CHANGED UNDER THE ADOPTED RULE if any is CHANGED; NOT
EVALUABLE if any graded lane is; FRAGILE added if any is FRAGILE. RGE1's G8 bound is checked against the re-run:
reported as BOUND CONFIRMED if every adopted least prediction lies inside RGE1's factors (1 +- 2q) for y and (1 +-
2q)^2 for X-ray (q = 0.183 / 0.143, `RGE1 RESULT.md:87-88`), else BOUND EXCEEDED (a statement about RGE1's bound,
not a word of row 41).

## 3. Part B: EUC18's F1a bracket on G3

RGE1's G3 driver (`rge1_euc13.py`) is re-stated in this folder (same loader wrap, same engine wrap, outputs to this
folder's `runs/euc13_<mode>/`) with two modes: **F1a_law** (law, R_e x 0.80 in f) and **F1a_adopted** (adopted,
R_e x 0.80). EUC13's `euc13.py` runs unmodified. Label: G3 Q1 and Q2 per footing are re-labelled with F1a_adopted
added to RGE1's brackets (Mm, Mp, F1b_adopted, read from RGE1's committed `runs/euc13_*/euc13_results.json`):
READING UNCHANGED / CHANGED as in RGE1 (adopted primary from RGE1's committed run), FRAGILE if any of the four
brackets differs, else ROBUST. Committed RGE1 labels (`RESULT.md:21-22`): Q1 ROBUST / ROBUST, Q2 FRAGILE / FRAGILE.

## 4. Part C: membership above v* re-solved with the boost

LNJ1's model rule (`lnj1.py:151-152, 224-225`): s = v_L(M) / v*(z), v_L proportional to M^(1/3) at fixed z. RGE1 fixed
s at the stars (EUC20's `s_model_*` at `log_Mstar_common`). Here the mass is the baryon mass the form's own solve
needs: **s_boost = s_model x (M_b,form / 10^log_Mstar_common Msun)^(1/3)** per lens and footing, where M_b,form is
10^b M_lane for a Euclid lens (b the boost solved by the wrapped engine in LNJ1's configuration: in-mask mass with
EUC17's and EUC19's masks, source at infinity, law S, the lane's footing) and B_star M_star + M_gas for a gas-lane
body (per family and setting). Each lens is solved twice: on the slow branch (s_slow) and on the fast branch (s_fast).
Membership variants (each lens on its own; no lens depends on another):
- **P (primary):** fast iff s_slow >= 1 (the boost the lens needs on the third-caustic layout puts it above v*).
- **F (bracket):** fast iff s_slow >= 1 or s_fast >= 1. **S (bracket):** fast iff s_slow >= 1 and s_fast >= 1.
- Reported counts per footing: consistent slow (s_slow < 1, s_fast < 1), consistent fast (both >= 1), two-way
  (s_slow < 1 <= s_fast), no self-consistent branch (s_fast < 1 <= s_slow).
A lens absent from EUC20's file stays slow (as RGE1).

**Gates re-run with membership P (brackets F, S):**
- Euclid rows 39, 40: G1, G4 (EUC17 `--A2`), G5 (EUC20's bins), G2 (EUC16's R3 recipe), G6 (EUC18's shortfall, no
  word), each through the lane's own code with RGE1's wrapper, by the same calls as `rge1_run.py:145-205` (re-stated
  in this folder); G3 (EUC13, Q1 and Q2) through the Part B driver. Words: each gate's own rule, as RGE1
  `FROZEN_CRITERIA.md:48-57`. Labels: READING UNCHANGED / CHANGED against the committed word; FRAGILE if F or S
  gives another word, else ROBUST. Per row: as RGE1 (`FROZEN_CRITERIA.md:63-66`), these gates only.
- Row 41: the Part A lanes rerun with membership P per body (F, S brackets), labelled as in Part A.
- LNJ1's own statistic (G7) is not re-graded: LNJ1 defines membership by the stars, and re-defining it changes its
  question. The fractions above LNJ1's band below and above v* under P are reported, no word.

## 5. Known answers (each must pass before any graded number is shown; a failure leaves the parts it covers NOT EVALUABLE)

- **KA-E (Euclid driver).** With membership = EUC20's file, this folder's driver reproduces RGE1's committed adopted
  runs: EUC17 A2 R1 / R2 statistics and words (`runs/adopted/euc17/euc17_A2_results.json`, points 1e-9, bounds
  0.01), EUC20 bins (`runs/adopted/euc20/euc20_bins_results.json`), and RGE1's printed adopted numbers G2 b_med
  +0.1847 / +0.1670, G6 share 0.2718 / 0.2472 (4 decimals). Law mode reproduces RGE1's KA6 (EUC17 A2, EUC20 bins,
  R3 b_med +0.1920 / +0.1735).
- **KA-B (Part B).** F1a_law's gate block and members equal EUC18's `runs/F1a/euc13_results.json` to 1e-9 (EUC18
  committed F1a: Q1 NO VERDICT / NO VERDICT, Q2 CEILING BROKEN / CEILING BROKEN, `EUC18 RESULT.md:60-61`).
- **KA-G1 (ESZ1 / EUC21, law mode = the adopted engines with the layout term zero and no fast lenses).** Least
  predictions per family and footing, primary and every bracket, equal the committed results file within 1e-9
  relative (ESZ1 37.18 / 171.3 / 2.03 and 32.41 / 144.6 / 1.86; EUC21 21.59 / 98.22 / 1.21 and 18.56 / 82.18 / 1.07,
  in 1e-6 arcmin^2), and the per-lens prediction columns equal the per-lens file's printed values (%.4e) exactly;
  the committed words come back from the committed numbers.
- **KA-G2 (EXR1, law mode).** Every per-lens prediction array of `exr1_arrays.npz` reproduced within 1e-9 relative;
  `exr1_a1.py` on the rebuilt arrays reproduces `exr1_a1_results.json` exactly (141.7 / 121.3 primary).
- **KA-G3 (EXR2, law mode, no substitution).** The run reproduces `exr2_a1_results.json` and `exr2_a1_per_lens.csv`
  byte for byte, and `exr2_a1.out` on every line without a time (26.01 / 22.34 at Z = 0).
- **KA-H (hand check in SI, independent route).** For one slow and one fast wide lens (G2, canonical, least
  setting), the adopted solve's gas is checked by an independent integration: scipy `quad` of the projection of the
  total enclosed mass (Sersic stars x B_star, the r^-2 gas, the law's cold mass from g_lawS, and M_b D or M_b C_ref
  taken directly from XJ1's `profile_E` and `Mph`, not through RGE1's tables or sign switch), in kg and m: projected
  mass inside R_E equals pi R_E^2 Sigma_cr within 1e-3; and the pressure at R_E by `quad` of rho g from R_E to the
  cut-off equals the harness's within 1e-3.
- **KA-M (membership arithmetic).** With b = log10(10^log_Mstar_common / M_lane) (the stars at the common scale),
  s_boost equals EUC20's s_model within 1e-9 for every lens.

**Wrong twin** (`--mutate`: the sign of D flipped through `RL.SIGN = -1`, outputs suffixed `_MUTATE`): KA-E and KA-H
must fail, the run prints no label and exits non-zero. If the twin passes either, the lane is NOT EVALUABLE.

## 6. Priors (written before any number)

- Part A: the slow wide lenses need slightly less gas (RGE1's G8 bound: 4 to 18 % less missing mass), the few fast
  ones (8 / 1 of 237 W) need far less or none. Least predictions fall by 10 to 30 % for B30 / B100 and by 10 to 40 %
  for the X-ray cusp (squared density). Every word stays: B30, B100 EXCLUDED, G2 NO POWER; EXR1 EXCLUDED; EXR2 CUSP
  EXCLUDED; READING UNCHANGED on every lane and footing (P ~ 0.9 each); EXR2 alt the most exposed (measured + 2 sigma
  is 31 % of its prediction) but holds (P ~ 0.85). BOUND CONFIRMED (P ~ 0.7; the outer field term was not in the
  bound).
- Part B: F1a moves Q2 up (smaller R_e, larger f correction); Q1 stays NO VERDICT, Q2 stays CEILING BROKEN; G3 labels
  unchanged (Q1 ROBUST, Q2 FRAGILE) (P ~ 0.85).
- Part C: Euclid lenses, b ~ +0.15 raises s by ~12 %, so lenses with s_model in [0.89, 1) join; with the reference
  their b falls (+0.16 dex extra mass), so many become two-way or inconsistent. Expect P ~ 150 to 400 / 40 to 120
  fast lenses. Words of G1 to G5 unchanged (P ~ 0.8); G3 Q2 may move (it sits on its line). Gas lanes: the gas
  multiplies M_b by ~3 to 5, raising s by ~1.5, so many W lenses (perhaps 40 to 70 % canonical) are fast under P;
  fast bodies under the reference need little or no gas, so least predictions fall sharply, and a cored family could
  fall to ALLOWED or NO POWER: READING CHANGED on at least one lane is plausible (P ~ 0.4), and FRAGILE likely
  (P ~ 0.6) because P, F, S differ most for these bodies.

## 7. Compute and files

At most two processes at once, `nice -n 19 python3 -I -B`, long jobs in the background and checkpointed per mode
(each mode writes its own output; a killed mode is re-run whole). The XFI1 hydro lane's processes are not touched.
Data only from `_external_data/` already on disk, no downloads. Scripts and outputs in this folder only; source lanes'
files are imported or executed read-only and every write they make is redirected here; the table cache is not
committed. No home paths, user names or e-mail addresses in any file. Lean: `REB1.lean` (exit 0) and
`REB1_MUTATE.lean` (must fail), compiled as RGE1 / RKB1 do, logs saved.
