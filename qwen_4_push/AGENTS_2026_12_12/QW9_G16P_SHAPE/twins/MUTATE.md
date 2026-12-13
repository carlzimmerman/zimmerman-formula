# QW9_G16P_SHAPE · twins (MUTATE)

Four mutations, each must **fail its frozen check on content**; each has a control that runs the same code with the
mutation undone and **PASSES**. Produced by `scripts/qw9_twins.py`; captured in `QW9_G16P_SHAPE_TWINS.out` and
`QW9_G16P_SHAPE_twins.json`. The script's summary line is `twins detected: 4/4 -> ALL DETECTED`.

| twin | mutation | frozen check | control (mutation undone) | base | twin | verdict |
|---|---|---|---|---|---|---|
| **T1** | carrier length removed: `mu -> 100x` (lambda = 50 pc), the response degenerates to the phantom | `q_rho(R1) > 0.30` (the carrier's smoothing must be present) | R1 base q_rho 0.668248 / 0.664038 > 0.30 | 0.668248 / 0.664038 | **0.100348 / 0.097702** | **DETECTED** |
| **T2** | swap footings: R1 with the alt a0, labelled canonical | the a0 tag (dev < 1e-6) | canonical tag dev 0 | 0 | **20.8509 %** | **DETECTED** |
| **T3** | flatten to spherical: the phantom replaced by its spherical average before smoothing | the source quadrupole at R_sun (base >= 0.50; content requirement > 0.10) | base quadrupole 0.85841 / 0.86194 | 0.85841 / 0.86194 | **0.00000** | **DETECTED** |
| **T4** | law-form blind: the LQ round shape labelled LC | the shape labelled LC must lie within 2 % of its own target `K_z = 71.056 / 72.389` | LC shape +0.00 % on both footings | 0.00 % | **-4.31 % / -4.62 %** | **DETECTED** |

Notes.

- **T1** is the degeneration the smoothing length controls: with `mu` 100x its value the low-pass passes the phantom
  through (grid q_rho 0.100 / 0.098, close to the exact field's 0.076 / 0.074 for a 50 pc smoothing), so the
  content check rejects it. A literal `mu -> 0` twin is the void (`mu^2 (-lap+mu^2)^{-1} -> 0`), not the phantom
  (DEPARTURES D6).
- **T3** is the D15-style trap: the smoothed twin's q_rho is **0.991577 / 0.991436**, which would pass G1
  numerically; only the content check (the disc source's quadrupole, 0.858 / 0.862 for the base vs 0.000 for the
  twin) rejects it. This is why the lane's q_rho gate is never read without the source's own shape.
- **T4** attacks the law-form fork directly: the LQ shape is a valid round shape, but it is not the LC shape; a lane
  that swapped the labels would report a shape it did not compute. The 4.3-4.6 % K_z gap is the fork's own size
  (section 7(iii) of `REPORT.md`).

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
