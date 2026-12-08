# EHS1 addendum A2: the same scan on the host-free HF230 lenses (committed alone, before any HF230 number)

2026-12-08. Asked by the coordinating chat while the B21 scan (criteria origin ccd0597c74, addendum A1 origin
286afa84bf) was running; B21 rows were already printing (not read for this file beyond the K0 lines and a progress
tail). **The frozen B21 rows, words and controls are unchanged.** Information only; adopts nothing; changes no gate
word. Post hoc, not blind: HFG1 and FMC6 were read.

## Records to state beside the word (in RESULT.md)

- **HFG1** (`closure_2026_12_04/HFG1_host_free_g11a_own_errors/RESULT.md`): on HF230 rule 6's outer groups fit
  (0.5-1.1 Mpc +0.034 / +0.031 dex, 0.8 / 0.7 sigma); FAILS via the innermost group (+0.109, 2.6 sigma canonical) and
  the chi^2. B21's 0.5-1.1 Mpc shortfall is absent around host-free lenses.
- **FMC6** (`closure_2026_12_05/FMC6_kids_line_for_form_c_layouts/RESULT.md`): already graded the law to R_3 and to
  r_ta on HF230. Law to r_ta, no cold: FAILS at G3M (-0.151 / -0.192). Its reading: KiDS asks for rule 6's structure.
- **XJ1** (`closure_2026_11_14/XJ1_exact_junction_zero_velocity_surface/RESULT.md`): the forest by settled radius:
  holds to 0.75 R_fold; NO VERDICT canonical / FAILS alt at R_fold; FAILS at 2 R_fold, the zero-velocity surface and
  3 R_fold.
- R_3 is about 0.07 r_ta on these harnesses (OSK1 0.0728; EFG1 R_set 51 kpc against r_ta 0.691 Mpc).

## Forest marking of each f (bookkeeping, frozen now)

Each grid f is marked against XJ1's table with R_fold = 0.49 r_ta (TAS1's caustic table, SLR2b, z 0.3,
self-similar): f <= 0.37 (0.75 R_fold) **FOREST HOLDS**; 0.37 < f < 0.49 **BETWEEN 0.75 R_fold AND R_fold (not
tabulated)**; 0.49 <= f < 0.98 **AT / BEYOND R_fold: NO VERDICT canonical / FAILS alt at R_fold, FAILS by 2 R_fold**;
f >= 0.98 **FAILS (>= 2 R_fold)**. XJ1's radii are a junction at the forest's redshifts; the mapping to f is
approximate and is information only.

## The HF230 scan

- **Harness:** FMC6's (ISO1's harness built for HF230, `iso1_g11a.py` exec'd read-only to its OLD_NB line; layout hook
  on M3_formB for sup R6cX, so the lens and the counted neighbours take the layout; HFG1's own data form DH / CH; KRR1's
  grade; CENTRAL corner).
- **Layout:** as the criteria section 2, x_e = f x_ta from the RGK1 node (ISO1's `node`), law unscaled inside (ISO1's
  E.Mph), variants N and D, the same f grid.
- **g_ext 0 only.** The field rows of A1 are not run on HF230 (cost: about 28 s per row on this harness; the meter is
  near Carl's line).
- **Rows:** five groups (logA, sigma), chi^2 / 48. **Words:** the same map as section 4 (ONE EDGE FITS ALL FIVE GROUPS /
  FITS INSIDE 1.1 MPC ONLY / NO EDGE FITS), the same best-f rule, the supply word from the B21 charge table at that f
  (the charge per lens bin does not depend on the sample's selection at fixed mass).
- **Controls:** K0-HF rule 6 through the hook reproduces HFG1's G1M and G3M logA within 1e-9; K0-FMC6 f = 1, variant N
  reproduces FMC6's "law to ta (U), cold out of none (piled)" chi^2 within 1e-6 relative, both footings. Fail -> the
  HF230 words read NOT EVALUABLE.
- Script `ehs1_hf230.py`, run once under nice; `ehs1_hf230.out` / `.json`.
