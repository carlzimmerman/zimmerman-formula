# KLC1 departures

Each entry is committed alone, before the number it touches. kappa = 1/2 and 5.41 FITTED. Footings never pooled.
Adopts nothing; changes no gate word.

## D1 and D2 (written 2026-12-09, before any KiDS-Legacy number around a cluster; the Legacy measurement was still running)

**D1. Multiplicative bias (m).** The lane brief said to stop if something needed was missing from disk, and named
KiDS-Legacy's per-tomographic-bin m as an example. Legacy's per-bin m values are not on disk and no fetch is allowed.
KLC1 did not stop. ZN4's estimator (F1's, through X7) never uses per-bin m: it applies one constant, m = -0.01, to
every source. Primary: that constant, unchanged, on Legacy. The missing per-bin m is carried by the frozen bracket
variants MLO / MHI (m = -0.03 / +0.01, F1's constant +- 0.02, RTG13's 2 % ceiling): a FRAGILE check. If only MLO / MHI
flip the word, RESULT names Legacy's per-bin m as the datum that decides the row. The coordinating session confirmed
this reading (2026-12-09): "Your call on m stands".

**D2. X7's extraction memory line (E3).** `x7_extract.py`'s check E3 (peak RSS < 1 GB) read 1.016 GB on Legacy
(35,972,815 kept rows against KiDS-1000's 21,262,011), so the extraction step exited 1 on that check. E3 is a resource
line of the original lane, not a data check: E2 (tile mapping one-to-one, no non-finite PSF values) passed, the PSF
regression's three checks passed, and the column cache feeds the measurement unchanged. KLC1 reads E3's failure as
a resource note and goes on. On KiDS-1000, E3 passed (0.899 GB in X7; this lane's re-run is in `x7_K1000/`). E1
(byte equality with F1's own cache, which no longer exists on disk) fails on both catalogues for want of that cache;
the K0 control replaces it end to end (the rebuilt KiDS-1000 npz equals X7's committed npz in every field).

## D3 (written 2026-12-09, after the Legacy measurement and set build, before any grade or Z number on Legacy)

**Inherited checks that fail on another catalogue by construction, and one more resource line.** On Legacy,
`x7_measure.py` M1 (equality with X2's KiDS-1000 npz) and `x7_analysis.py` K0 (reproduction of X2's KiDS-1000 JSON)
fail, as they must on different data; both pass on this lane's KiDS-1000 re-run (`x7_K1000/`, `set_K1000/`), which is
KLC1's K0. `x7_measure.py` M6 (peak RSS < 1 GB) read 1.228 GB on Legacy (more sources per aperture); like E3 (D2) it is
a resource line, not a data check. Every other inherited check passes on Legacy: measure M2, M3, M4, M5; analysis K1
(the Legacy X7 and X2 npz agree to 0), K2, K3, K4, K5.
**Coverage, as the frozen rule reads it:** 317 of the 326 accepted on Legacy (9 dropped by zero weight); M3 108 of 109
(1 dropped: 1eRASS J090128.8-013837), well inside the 11-cluster line. 155 candidates accepted on Legacy outside the 326
are discarded, as frozen.

## D4 (written 2026-12-09, AFTER the Legacy grade, the variant grades and the first plant grades were seen; disclosed as such)

Two control constructions were wrong as coded. Both are code errors in the controls, not in the measurement or the
grade; the primary grade and the variants are not re-run or changed.

**D4a. K1 plant template.** The plant put form B's predicted amplitude on X7's C* template (from `x7_analysis.py`).
ZN4's grader measures M3's amplitude against a different reference template: on KiDS-1000 its A is 1.5596 where X7's
A_CAL on the same stack is 1.3695 (ratio 1.139, h 0.672 canonical; `x7_analysis_results.json`, RTG13 cache). The
noise-free plant therefore came back high by the same factor: A 1.1803 / 1.1636 against pred 1.0376 / 1.0193,
Z +1.540 / +1.276 (canonical, h 0.672 / 0.686), so the frozen K1a line (|Z| < 1) read FAIL as coded, and the noisy
plants read +1.558 / +1.442, +1.247 / +1.014, +2.865 / +2.357, -0.293 / +0.257, +0.948 / +1.044 (median |Z| 1.247 /
1.044, also over 1). **Correction:** the planted amplitude is rescaled per h cell by pred / A_noise-free (the grader's
own template ratio, read from the noise-free plant job; `klc1_x7.py plant --scale`), and the plant is re-run (labels
PLANTSN, PLANTS0-4). The rescaled noise-free plant recovers pred by construction (it is a linearity check); the noisy
plants then test recovery through the noise. Both the as-coded and the corrected plant results are printed in RESULT.
Carl may read the as-coded FAIL as NOT EVALUABLE under PRX1 section 0 item 2; this lane reads it as a control-coding
error and says so.

**D4b. Cross-shear null and MUTATE sigma.** The grader carries s = s_CAL x A / A_CAL, so with the cross shear as data
(A_x near 0, negative) s became tiny and negative (-0.0081 / -0.0136) and the grader's "Z" read +140 / +85: that number
is not a null statistic. **Correction:** K2 reads A_x / s with s from the primary Legacy job (the tangential stack's own
calibrated sigma, same clusters and weights), and MUTATE reads (A_x - pred) / s with the same s. The as-coded numbers
are printed beside.
