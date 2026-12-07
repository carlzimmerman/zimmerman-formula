# HRC1 FROZEN CRITERIA: does the gas-rich ultra-diffuse low persist in resolved HI rotation data where the tilt cannot rescue it?

Frozen 2026-12-07 (UTC), committed alone, BEFORE any newly fetched rotation value is read. Governing decision:
`closure_2026_12_07/OWNER_DECISION_2026-12-07c_HUD_RESOLVED_CURVES_FETCH.md` (GO "Yes, fetch them"). TEST lane. Adopts nothing.

## Disclosure (what this lane is NOT blind to)

NOT BLIND. Before freezing I read: HIW1's eight resolved outer speeds and their Delta values (`hiw1_resolved.out`:
MP2019 six, AGC 114905 MP2024, AGC 242019 Shi+2021; -0.37 to -1.17 dex in g with UDP1's point-mass prediction and
Leisman masses); MIR1's six channel-map rows and its pooled -0.195 / -0.214 dex in V; the heads of WRB1, INC2, TRG1,
CDT1, RDU1; UDL1's census table (published headlines, e.g. MP2022 V_flat about 23 km/s, i = 32 +- 3; Shi i about 72).
Census step (metadata only, arXiv API, 10 calls, titles and abstracts): no FRIDA rotation-curve paper (FRIDA II or later)
is listed as of 2026-12-07 02:40 UTC (only FRIDA I, 2611.14635). A new paper after 2026-11-19: 2611.35656 (MeerKAT MALS
group; abstract says tilted-ring models for seven galaxies including UDGs AGC 748816 and AGC 110319; abstract headline:
AGC 748816 shows "the clearest upward displacement" from the BTFR, not compelling). No other newly fetched file has been opened.

## Sources in scope (fetch only after this commit)

arXiv e-print sources of: 1909.01363 (MP2019), 2004.14392 (MP2020), 2112.00017 (MP2022), 2404.06537 (MP2024),
2101.01282 (Shi+2021), 2101.01753 (Gault+2021), 2204.05981 (Kong+2022; reuses MP / Shi curves, so it gives no new row),
2409.18825 (Siljeg+2024), 2602.18128 (Adams+2026 MIGHTEE), 2611.35656 (MALS group), 2509.15340 (Dudley+2025),
2601.12513 (Siljeg+2026). Mirashi+2026 (2605.17253) is used only through MIR1's printed rows (no re-fetch).
Raw files in `raw/` (not git-added), logged in `FETCH_LOG.md` (URL, bytes, sha256). Parsed by my own scripts with
`python3 -I -B`; nothing from a download is executed. Figures are never digitised: a curve given only as a figure is
recorded "figure only", and the paper's tabulated outer speed is used if it has one.

## Sample rule

1. A galaxy counts if the source paper itself labels it UDG / HUD / ultra-diffuse (text or table). Dwarfs the paper
   calls "diffuse dwarf", "dark galaxy candidate" or "LSB" without the UDG label are listed and excluded.
2. Main sample = rows whose speed comes from a tilted-ring or 3D kinematic fit (2D velocity field or 3D cube model),
   with a tabulated speed at a stated radius. Channel-map or line-width speeds (Mirashi+2026; MIR1) are NOT in the main
   sample; they are reported as a sensitivity row set only.
3. One row per galaxy. Precedence when several papers give the same galaxy: the most recent paper that tabulates a
   resolved speed for it (so AGC 114905: MP2024 > MP2022 > MP2020 > MP2019; MP2019 six: MP2020 > MP2019 if MP2020
   tabulates them). Superseded rows are reported as information.
4. NEW flag: a row is NEW unless the same galaxy with the same source paper is among HIW1's eight or MIR1's six.
   (HIW1's rows used UDP1's point-mass prediction and Leisman masses; this lane re-grades them with the papers' masses,
   so "already in the record" means the speed and tilt, not the Delta.)

## Inputs per row (the paper's own)

D (and its error), tilt i (and error; and how it was measured: HI kinematic, HI morphology, optical), outermost
resolved radius R_out, circular speed V_c(R_out) (asymmetric-drift corrected if the paper gives it, else its rotation
speed, flagged) and its error, M_HI, M_star, R_HI (radius where Sigma_HI = 1 Msun/pc^2), stellar R_d (or R_e / 1.678).
Missing values, frozen fallbacks (each flagged in the table): M_star from the earliest census paper that gives it, else
the row is listed NOT GRADED; R_HI from the HI mass-size relation log10 D_HI = 0.506 log10 M_HI - 3.293 (kpc); R_d =
0.2 R_HI; D error = MIR1's sigma_D (200 km/s / H0 70 in quadrature with 5 %); tilt error 8 deg; speed error 10 %.

## Law and mass model (record machinery, imported read-only)

Law, external-field average, FRIDA median Sigma_HI shape and the ring-code disc force are taken from MIR1's
`mir1.py` (itself copied from FRD1 / U320), loaded read-only by executing its source up to its evaluation section
(the same pattern as FRD1's `frd1_grade.py`). nu(y) = 1/2 + sqrt(1/4 + 1/y); a0 = 9.360324825027975e-11 (canonical)
and 1.1312035414413022e-10 (alt) m/s^2; footings never pooled. Gas = M_HI x 1.33 (helium, as FRD1 / MIR1) on the
FRIDA median shape scaled to the row's R_HI (the paper's own tabulated Sigma_HI profile is not used, to keep one rule);
stars = exponential thin disc (thickness 0.3 kpc as the ring code) with the paper's M_star and R_d.
Central: disc geometry, M_star x 1, external field e = 0.01 a0. Bracket (systematic, each one at a time):
M_star x 0.5 and x 2; geometry point mass (all baryons at the centre); e = 0 and 0.05 a0; helium 1.36.

## Statistic

Delta = log10(g_obs / g_law) at R_out, g_obs = V_c(R_out)^2 / R_out, g_law from g_N(R_out), both footings.
Curve average (reported, not in the word): where >= 3 tabulated points have R >= 0.5 R_out, the mean Delta over them.
Per-row random error s_row (dex), in quadrature: speed 2 eV / (V ln 10); tilt: half of |2 log10(sin(i+ei)/sin i)| +
|2 log10(sin(i-ei)/sin i)| (i+ei capped at 90); distance: |Delta(D+eD) - Delta(D-eD)| / 2 (recomputed through the law).
Class mean M = weighted mean with weights 1 / s_row^2. Random error E_r = max(sqrt(1 / sum w), SD / sqrt(n)).
Systematic error E_s = the largest |M(corner) - M(central)| over the bracket corners above (a corner moves every row).
Combined E = sqrt(E_r^2 + E_s^2). ANY comparison of two measured numbers uses the combined error of both.

## Tilt-safe subset

Rows with the paper's HI or kinematic tilt >= 55 deg (an optical-only tilt does not qualify). Sensitivity: 50 and 60
deg (reported, not in the word).

## Words (frozen; each footing separately; tilt-safe subset at 55 deg)

- **LOW STANDS WHERE TILT CANNOT RESCUE**: n >= 5, M <= -0.15 and M + 2E <= -0.05.
- **TILT-SAFE SUBSET ON THE LAW**: n >= 5, M - 2E >= -0.15 and M + 2E <= +0.15.
- **TILT-SAFE SUBSET HIGH**: n >= 5, M >= +0.15 and M - 2E >= +0.05.
- **MIXED**: n >= 5 and none of the above.
- **NOT EVALUABLE**: n < 5, or any planted control fails. Then every number is information only.
The record's class line is 0.15 dex.

## Tilt-slope test (all main-sample rows, each footing)

Weighted least squares of Delta on x = log10 sin i, weights 1 / s_row^2; sigma_b from the WLS covariance times
max(1, sqrt(chi2 / (n - 2))). Systematic corners move all rows together and are not in sigma_b. Needs n >= 5.
Words: **TILT SLOPE PRESENT** if b - 2 sigma_b > 0 (the artefact reading predicts lower catalogued tilt with a larger
low, i.e. b > 0); **NO TILT SLOPE DETECTED** if |b| <= 2 sigma_b; **NEGATIVE SLOPE** if b + 2 sigma_b < 0.
A detected slope only says the low varies with tilt; NO TILT SLOPE DETECTED is read together with the power below.

## Planted controls (must pass before any word is read)

Mocks use each row's own R_out, masses, tilt, ei, eV and eD (the input columns, not the measured speeds' Delta).
1000 realisations each, seed 20261207; each row's Delta drawn as truth + Gaussian noise with that row's s_row.
(a) truth on the law (Delta = 0): the tilt-safe word must be TILT-SAFE SUBSET ON THE LAW in >= 80 % of realisations.
(b) truth planted -0.6 dex: LOW STANDS WHERE TILT CANNOT RESCUE in >= 80 %.
(c) truth on the law with a face-on tilt bias: true i = i_cat - 20 deg x (90 - i_cat) / 60 (floor 3 deg); the mock
    speed is made at the true tilt and deprojected at i_cat, so truth Delta = 2 log10(sin i_true / sin i_cat). The slope
    word must be TILT SLOPE PRESENT in >= 80 %.
The control fractions are also the POWER statement; it is computed from the input columns and committed (hrc1_power.out)
before the outcome is computed. If (a) or (b) fails, the subset word is NOT EVALUABLE; if (c) fails, the slope word is
NOT EVALUABLE. A failed control is reported as plainly as a pass.

## Mutation

`--mutate` sets nu = 1 (Newton), writes separate files (hrc1_MUTATE.json / .out). It must change the tilt-safe word
on each footing; if the main word is NOT EVALUABLE for n < 5, the mutated tilt-safe mean must instead move by > 0.10
dex. If it does not, the run is reported VOID.

## FRIDA

If a FRIDA rotation-curve paper or public table exists, check every hash in FRD1's SEAL.md with `shasum -a 256` first,
then grade with FRD1's `frd1_grade.py` unchanged, outputs in this folder, reported first and separately. Census at
freeze time: none listed on arXiv (2026-12-07 02:40 UTC).

## Distance

No primary (redshift-independent) distance exists for any of these galaxies (TRG1). Distances are the papers' own
(Hubble flow or flow-model); this is a stated limit, not fixed here. Per row g_obs / g_law scales with distance as the
distance error term above.

## Two readings, at equal strength, in every result

Law reading: the class is on the law and the measured speeds (or tilts, distances, non-circular motions) are wrong.
Data reading: the speeds are right and the law misses the class.

## Wording

Never "confirms / supports / rules out / proves / favours / closes / derives". The cold component is cold dark energy,
a gravitating field component, never a particle and never "cold dark matter".

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
