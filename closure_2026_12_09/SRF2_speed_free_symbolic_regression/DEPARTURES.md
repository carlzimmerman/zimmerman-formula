# SRF2 departures

## D1 (written after the leak test and before any control, search or grade number was seen)

**What the leak test found.** L2 flagged six combinations as tight in the HUDs only (`srf2_leak.out`). The main one is
`0.29 fg + 0.498 lsig + lq` (SD 1.7e-3 in the HUDs against 0.116 in SPARC). Algebraically it is not a recipe
difference. Wang's R_HI depends only on M_HI, and M_HI = fg M_b / 1.33. So lsig / 2 + lq = -0.5 log10 fg + const
**in both samples**: r_h cancels, and the combination is a function of fg alone. It is tight in the HUDs only
because their narrow fg range (0.71-0.93) sits near the stationary point of `0.29 fg - 0.5 log10 fg`. The other
flags are the same relation seen through lsigs and lgk.

**What is done.** The frozen mechanical rule runs as written: drop lsigs, then fg. The search runs on
{lmb, lms, lrh, lsig, lgk, lq}. Gas fraction can still be reached, because fg = 1 - 10^(lms - lmb) is an expression the
GP can build. This choice is conservative and is not a departure.

**The departure (diagnostic only).** fg is the most separating speed-free feature (AUC 0.908), and the flag that
removed it is a shared identity, not a construction leak. So one reduced diagnostic grid is added: all 8 features,
entries E1, E2, E3, operator set O2, caps 10, 15, 20, 25, seeds 0 and 1, both footings (48 runs, tag prefix `DFG_`).
It is graded in full, exactly as section 4.

- It is reported beside the main search.
- **It never sets the lane word.**
- A survivor here would be reported as "survivor with fg, which the frozen leak rule removed".

**K1 fitness (an unspecified detail, fixed before K1 ran).** The plant is recovered with a regression fitness: the
mean |D'| over the 258 rows, using the same GP, operators and mutations. The section 5 surrogate constrains only
medians and bands, so it could not test recovery of a planted shape. Everything else in K1 is as frozen.

**No grade number had been seen** when D1 was written. Only the leak test (`srf2_leak.out`) and the F = 0 baselines
had been printed.

## D2 (written AFTER a partial report had been seen; red-team checks, reported beside the frozen word)

**What had been seen.** A report on the first ~12 % of the GP grid plus the PySR leg, run to debug the report code. On
canonical it showed 32 expressions that SURVIVE by the frozen grade, and 1 on alt (PySR). Many divide by `lms`
(log10 M_star / 1e8 Msun), `lmb`, or `lq`, or raise their ratios to high powers.

`lms` crosses zero inside both samples (HUD 5-95 %: -0.07 to 0.73), so an expression like `0.617 - lrh / lms` has a
pole at M_star = 1e8 Msun exactly. That point is fixed by the round-number unit chosen for the feature (srdata's
convention), not by any physics. Near a pole, the frozen A6 measures the 10-90 % window of a range dominated by the
divergence, so it can read wide while the applied correction (clipped to [-3, 0]) is a hard step. This is the same
class of grader blind spot as erratum E2.

**The frozen word is not changed.** It is computed exactly as section 8 says, from the full grid.

**What is added: red-team checks R1-R3 on every frozen survivor, printed beside the word:**
- **R1 applied-correction width.** The fixed A6 (VFR1's widths_fixed), measured on the applied correction
  clip(F, -3, 0) instead of raw F. Line 0.20 dex, as frozen.
- **R2 measurement jitter.** M_star, M_gas and r_h of all 280 galaxies are perturbed by independent Gaussian
  0.05 dex (seeds 0-4), the features are rebuilt with the same recipe, and the expression is re-graded with the frozen
  grader. It passes R2 if it SURVIVES in at least 4 of the 5 draws.
- **R3 unit zero-point.** Every mass-type log feature (lmb, lms, lsig, lgk) is re-referenced by delta = +0.5 and
  -0.5 dex, and lrh by +0.3 and -0.3 dex (lq is a ratio and does not move). The expression's decimal constants are
  then refit by the GP's own constant hill-climb on the section 5 surrogate (300 steps, fixed seed; integer
  exponents are structure and are not refit), and it is re-graded. It passes R3 if it SURVIVES in all four. A law of
  nature cannot depend on the unit a mass is quoted in, once its constants are allowed to follow the unit.

A frozen survivor that passes R1, R2 and R3 is called **RED-TEAM SURVIVOR**. The plain-words verdict in RESULT.md
leads with the frozen word and gives the R1-R3 count beside it. Neither changes a gate word.

**Stage 3** (G10b tilt, G10d ellipticals, and the G1 / G3 / G6 statement) is run on RED-TEAM SURVIVORS. If there are
none, it is run on the five frozen survivors closest to the lines, and that is stated.

## D3 (written after the full grade and red team had been seen; information only)

- The fg-diagnostic survivors (D1) are put through the same R1-R3 checks (`srf2_redteam_dfg.py`). In R3, lsigs is
  re-referenced along with the other mass-type features; fg is dimensionless and does not move. The shift table
  gained `lsigs`, which no main-search expression uses, so the main red-team numbers are unchanged.
- Stage 3 also prints the G10b proxy for every frozen survivor, not only the five chosen ones.
- `survivors_<footing>.json` is written for the hold-out lane HLD1, at its request. This lane read no hold-out data.

None of these changes a word.
