# SYN13 candidates: lens sets, sham, recount, controls (committed alone, before any stack or model number of this lane)

2026-12-21. Rules: `../FROZEN_CRITERIA_SYN13.md` (9fc0a4bcbd). Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.

## What the record already says (git grep over all tracked folders)

- CFG502: the "isolated" lenses are not well isolated. The rule looks 10 Mpc along the line of sight; two galaxies at the same true distance differ by about 115 Mpc (measured) because the distances are photometric.
- CFG519: 22.3 +- 0.4 per cent of these lenses are satellites in a GAMA group. KSI1: 81 per cent of 23,709 centrals fail the same rule with spectroscopic distances. KIL1 drafts the same point as a note.
- CFG96, CFG109, CFG446, CFG485 split the same list by colour, window or host; RAW11's f20 and f30 rows are the stricter windows on G11a. LSI1 and P2 did spectroscopic isolation with too little power.
- ISO1 recounted neighbours round the 181,477 with the old pool: chi2 199.1 / 195.8, and the word did not move for windows of 10 to 460 Mpc.
- Only GAP1 has met the blank masses. Its control (23.9 per cent in the 10 Mpc window; 23.0 to 24.1 per cent at 20 to 160 Mpc) and the lead's count (24.6 against 25.1) say most of the "missed neighbours" are chance.
  Both were known before this file.

## Part A, lens sets (all from W10 = `lr_lenses.npz`, 181,477)

- **all**: W10. **clean**: W10 without the 42,859 of GAP1's mask (recomputed here and compared).
- **sham**: W10 without lenses that have a blank galaxy with log M* (MASS_BEST + 0.15) above the lens's less 1, within 3 Mpc comoving across the sky (angle 3 / chi, true angles, right ascension 0 handled by unit vectors), and
  100 <= |dchi| < 110 Mpc, in front or behind. Removed number must be within 5 per cent of 42,859, else NO VERDICT.
- Information: **sham2**, the same at 150 to 160 Mpc.
- Data: RAW11's per-lens sums, variant `A|0.2|pt|none`, randoms and boost on, as `raw11_info.py` uses them (no hemisphere reweighting; its D8 reweighting is a side row). Grader `grade_S`, unedited.
- Model: ISO1's `build()` with the set's own mask and own neighbour counts from the **filled** pool, CENTRAL, variant c.
- D = log A(clean) - log A(sham) in the 0.5 to 1.1 Mpc group. Error: leave one of the 200 patches out of both sets together, refit the levels, keep each set's full covariance and model fixed.
  Error = sqrt(199/200 x sum of squared departures from the mean). Each footing has its own word, which needs both catalogues.

## Part B, recount

- ISO1's `iso1_nb.py` is executed read-only: the catalogue and flag blocks with the old pool, then its counting block with blank masses filled (MASS_MED not above 6.85 and MASS_BEST above 6.85: log M* = MASS_BEST + 0.15).
  Lenses, their masses and the background partners (same seed) do not change; only neighbours are added.
- Lens sets: W10 (ISO1, the graded row) and the 40,667 host-free lenses (SLS1's counts, behind the older 319.0 / 316.9).
- Grader: ISO1's `iso1_g11a.py` build and KRR1's `grade` and `corner_set`, which return 199.1118 / 195.8267 for form B. The law alone uses `M3_arm("LAW")` from `NWT4_density_band/nwt4_g11a.py`, the current script that
  returns 127.03 / 95.08 (through FREECOLD's `fc_model.py`). The neighbour bookkeeping is the same for both.
- Variants c, m, p with ISO1's word (PASSES / NOT DECIDED / FAILS). A case the criteria do not name (chi2 above 73.68 but a variant's word changed) will read NO VERDICT and be said plainly.
- Window: the stored counts use |dchi| < 230 Mpc, real minus background. With a scatter of 0.016 (1 + z) per galaxy a pair scatters by about 107 Mpc, so 230 Mpc should hold about 97 per cent of true neighbours. Checked by
  regrading with the 460 Mpc counts that the same code returns. Information, no word.
- Extra mass by type of doubt: every added galaxy has MASS_BEST only. I report the share above log M* 11.5, where GAP1 did not trust it, and a grade with those left out.

## Controls

1. Old pool returns `iso1_nb_iso.npz` and `sls1_nb.npz` exactly, key by key.
2. Stored grades: form B to 1e-6, law alone to 0.02, RAW11's W10 and f20 rows (old counts) to 0.002 dex in every group, both catalogues.
3. MASS_BEST less MASS_MED where both exist: median, 16 to 84 per cent.
4. Plant, eight seeds: each blank galaxy keeps mass and distance and goes to a random place inside the footprint (cells of 0.1 degree that hold an unmasked galaxy). The mean shift of every group must be within 3 standard errors of zero, or
   below 0.005 dex.
5. MUTATE A: the clean stack's lensing signal halved beyond 0.45 Mpc only (halving all of it would be absorbed by the fitted level). The word must become LEAK MATTERS.
6. MUTATE B: blank masses times 30. The line is one-sided, so a wildly wrong model can also stay above 73.68 and leave the word alone; if so I say it. A second plant then tests the word: the data are replaced by form B's own
   recounted curve, and the word must become WORD WOULD CHANGE. MUTATE runs write their own files and exit 1.

## Expected

Part A LEAK DOES NOT MATTER 0.6, NO VERDICT 0.25, MATTERS 0.15 (criteria). My guess: D within 0.03 of zero, its error 0.03 to 0.05, so the 0.05 limit is the main risk. Part B WORD HOLDS 0.9; the blank galaxies are heavy, so the
neighbour term should grow and the 1.3 to 2.7 Mpc shortfall shrink, with little change at 0.5 to 1.1 Mpc.

If Part A reads DOES NOT MATTER it clears the blank-mass fault only. A 10 Mpc window hardly tests isolation at all; f20 and f30 are the evidence on that.

Termination line: SYN13; information only; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
