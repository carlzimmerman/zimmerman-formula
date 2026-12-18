# SB5 — RC3 B-V colour for the SPARC sample: same direction, no independent power

Information only; no gate word. 2026-12-18.

CDS/SIMBAD TAP was unavailable (Page unavailable CDS); the CfA VizieR mirror's FTP copy of
RC3 (`vizier.cfa.harvard.edu/ftp/cats/VII/155/rc3.gz`, ReadMe: B-VT at bytes 253-256) was
downloaded and parsed; names matched after removing spaces and leading zeros. 95 of 175
SPARC names have a B-VT; **87 of the 153 baseline rows** (the misses are dwarfs/irregulars:
CamB, DDO*, ESO*, F*, ...).

## Slopes of log10(a0_eff/a0) (record rows, canonical, n 87)

| regression | slope(s) | sd resid |
|---|---|---|
| B-VT alone | **+0.340 +- 0.172** (z +2.0) | 0.285 |
| log SBeff alone | +0.124 +- 0.043 (z +2.9) | 0.278 |
| B-VT + log SBeff | B-VT -0.059 +- 0.256; SBeff +0.135 +- 0.066 | 0.278 |
| B-VT + SBeff + T | B-VT -0.038 +- 0.294; SBeff +0.143 +- 0.083; T +0.004 +- 0.023 | 0.278 |

corr(B-VT, log SBeff) = +0.754; corr(B-VT, T) = -0.806 (redder = earlier type).

## Reading

- Colour alone points the same way as SBeff/type/gas fraction (redder/older -> larger
  a0_eff, +0.34 +- 0.17), but adds nothing beyond SBeff (B-VT term -0.06 +- 0.26 once SBeff is
  in). The sample is small and RC3 colours are heterogeneous.
- All the observables (SBeff, T, fg, MHI/L, B-V) remain one degenerate direction: the a0_eff
  anomaly is a formation-history/age trend, not yet separable from "surface brightness".
