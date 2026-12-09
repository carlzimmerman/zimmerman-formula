# BPL1 frozen criteria: is RHI_MEASURE's G10c pass a like-for-like result, or a radius-convention artefact?

Lane id BPL1 (checked free 2026-12-09). Opened on Carl's "Yes, check it". Written and committed alone, before any
like-for-like number was computed. Information only. Adopts nothing, changes no gate word: G10c stays FAILS / FAILS.
kappa = 1/2 and 5.41 FITTED. No network.

## The question

DeepSeek's RHI_MEASURE (`deepseek_push/AGENTS_2026_12_09_WAVE8/RHI_MEASURE/`) reports that G10C_FIRST's band-pass
passes G10c (3,915 feasible `(q1, q2, n)`, AUC 1.000) when the HUDs' key radius is `3 R_HI`. The key is
`q = y / 0.015`, with y the baryonic field over a0 at the key radius. The two samples set their key radius in
different ways:

- **SPARC:** at its rows' own radius, the mean of the outer three tabulated radii (`R_meas`).
- **HUDs:** at `k r_h` with `k = 3 R_HI / r_h` (R_HI from Wang+2016, FRIDA-calibrated).

If the pass needs the HUDs keyed further out, relative to their HI disc, than SPARC is, then the separation comes
from how the samples are built and is not a result.

## Readings (the band-pass grid, the four words, W3 and the scan are RHI_MEASURE's, imported unchanged)

| id | HUD key radius | SPARC key radius | role |
|---|---|---|---|
| K0 | RHI_MEASURE's routes (k = 3; calibrated 3 R_HI) | `R_meas` | reproduction: must give 0 and 3,915 feasible |
| **L1** | `rho_SP x R_HI,cal`, with `rho_SP` = median over SPARC's 153 rows of `R_meas / RHI` (SPARC Table 1's RHI) | `R_meas` | **primary**: both samples at the same multiple of their HI radius |
| L1lo / L1hi | as L1, with rho at SPARC's 16th / 84th percentile | `R_meas` | bracket |
| **L2** | `3 R_HI,cal` (DeepSeek's) | `3 RHI`, point mass `M_b = 0.5 L36 + 1.33 MHI` | both at three HI radii |
| L3 | `1 R_HI,cal` | `1 RHI`, point mass | both at one HI radius (information) |

SPARC's residual D, the HUDs' D and every nu are unchanged; only the key q moves.

## Words

| word | condition |
|---|---|
| **CONSTRUCTION ARTEFACT** | L1 and L2 both give 0 feasible points |
| **SURVIVES LIKE-FOR-LIKE** | L1 and L2 both give > 0 |
| **SPLIT** | otherwise |

Printed beside each reading: AUC of q (HUD vs SPARC faint), best 105 median with the SPARC words held, and the MC pass.

## By-hand guess (before any number)

SPARC's `R_meas` sits near 1 RHI, so L1 puts the HUDs near `1 R_HI` (k about 3.3), close to the record's 3 r_h. The
pass vanishes there (0 feasible). Under L2, SPARC's q drops by about 9x along with the HUDs'. The window then has to
move with it, so I guess 0 feasible there too. Overall guess: **CONSTRUCTION ARTEFACT**.
