# EUC22 (EUCLID DR1 PHZ TOTAL-LIGHT MASSES ON THE ECLIPSE LENSES): RESULT

2026-11-19. Criteria: `FROZEN_CRITERIA.md`, written before any per-lens PHZ value was fetched. Not committed (the
lane has no commit rights); the criteria file's mtime precedes the fetch output's.

κ = ½ FITTED. Footings never pooled. Adopts nothing; no ledger or scorecard edited (CJ1 rows 39 / 40 untouched).

## Verdict (law S, canonical / alt)

| Row | Word on PHZ masses | Label | EUC1 as committed | EUC17-A2 (in-mask corrected) |
|---|---|---|---|---|
| R1 EUC1 ceiling, source at infinity | **CEILING BROKEN / CEILING BROKEN** | **FRAGILE** (alt flips to NO VERDICT under BL1, BL3, H1, K1) | NO VERDICT / NO VERDICT | CEILING HOLDS / CEILING HOLDS |
| R3 EUC1-F, certified source redshifts | **NOT EVALUABLE / NOT EVALUABLE** (8 of 11 lenses pass the PHZ cuts; N ≥ 10 required) | ROBUST | NO VERDICT / NO VERDICT | NO VERDICT / NO VERDICT |

R1 numbers (Q, N = 2,411): f₂₅ = 0.320 [0.302, 0.338] canonical, 0.293 [0.275, 0.311] alt; b_med +0.127 / +0.102.
Law B: 0.392 / 0.368. The same 2,411 lenses with the ECLIPSE mass read 0.148 / 0.130 (NO VERDICT) and with the
EUC17 mask-corrected mass 0.058 / 0.050 (CEILING HOLDS): the subset reproduces both earlier words, so the change
is the mass scale alone.

R3 point values (N = 8): b_med +0.641 [+0.462, +0.739] / +0.623 [+0.446, +0.727]; all 8 above 0.25. The same 8 with
the ECLIPSE mass +0.450 / +0.431, mask-corrected +0.225 / +0.207.

## Offsets (dex, Q)

| | median [95 %] | 16–84 % |
|---|---|---|
| PHZ (Chabrier, raw) − ECLIPSE (Salpeter) | −0.351 [−0.359, −0.343] | −0.549 to −0.195 |
| PHZ (+0.24 to Salpeter, z-rescaled) − ECLIPSE | **−0.131** [−0.138, −0.123] | −0.291 to +0.008 |
| PHZ (Salpeter) − EUC17 mask-corrected | **−0.219** [−0.226, −0.211] | −0.402 to −0.069 |
| z_PHZ − z_ECLIPSE | +0.014 | −0.078 to +0.116 |

By θ_E (PHZ − ECLIPSE): −0.167 (< 1.0″), −0.092 (1.0–1.3″), −0.043 (1.3–1.7″), −0.011 (≥ 1.7″).

**The total-light mass is below the in-mask mass.** On one SED model that cannot happen (total ≥ in-mask), so the
gap is a mass-to-light scale difference between the pipelines (NNPZ trained on COSMOS2020 versus Prospector), not
an aperture effect. EUC1's criteria already recorded ECLIPSE as about 0.23 dex above Euclid NNPZ. EUC12 found the
uncorrected ECLIPSE scale within about 0.05 dex of Auger 2009 and DESI CIGALE, so PHZ sits about 0.1 dex below those
external scales. The flip of R1 is therefore a question of which mass scale is right, not a new physical result.

## Blending

Terciles of `eclipse_vis_ratio_ls_l` (cuts 0.130, 0.322). Bright-arc lenses (median ratio 0.556) minus faint-arc
lenses (0.075): PHZ − ECLIPSE is **−0.124 [−0.142, −0.105]**; matched in (log M_ECL, z_ECL) −0.096 [−0.117, −0.079].
**The sign is the opposite of the one the criteria expected.** Blue arc light in the Kron flux lowers the inferred
mass-to-light ratio more than it adds flux. Small-θ_E lenses, whose arcs sit close in, read lowest. This bias raises
b, which works against the law. Guard BL1 (bright-arc third removed, N = 1,607) still reads 0.303 [0.281, 0.325] /
0.271 [0.250, 0.293]: canonical BROKEN, alt NO VERDICT with its lower bound on the line.

## Brackets (R1 f₂₅ canonical | alt)

BL1 0.303 | 0.271 (NV) · BL3 (|Δz| ≤ 0.1(1+z), N 2,040) 0.286 | 0.259 (NV) · IMF1 +0.20: 0.375 | 0.341 · IMF2
+0.25: 0.309 | 0.284 · H1 h = 0.70: 0.290 | 0.265 (NV) · Z0 no z rescale: 0.295 | 0.269 · K1 Kron/0.9: 0.273 | 0.248
(NV). BL2 was not run because `blended_prob` is null for every row.

## Checks

K0: the imported EUC1 code reproduces EUC1's R1 f₂₅ exactly (0.0). K1: the shift identity holds to 2e-14. K2: 95.5 %
of the MER-id lenses are in the PHZ table; MER positions equal ECLIPSE's (median separation 0.000″). Cuts: 136 have
no MER id, 136 have no PHZ row, 509 fail `phys_param_flags = 0`, 0 fail det_quality / spurious. Newton twin
(a₀ → 0): f₂₅ 0.558 / 0.558, rises on both footings, exits 1.

## Power against Newton

At R_E the median Newtonian baryonic pull is 3.0 a₀ (canonical) / 2.5 a₀ (alt). The required mean pull
G M_min / R_E² is 6.3 / 5.2 a₀. The saturated cold pull (≤ a₀) can supply at most about 16–19 % of what is needed.
Law against Newton moves b_med by 0.16 / 0.19 dex (+0.127 / +0.102 against +0.287). That is smaller than the
Chabrier–Salpeter IMF gap (0.20–0.25) and than the PHZ-versus-Prospector scale gap (0.13–0.22). Low power: these
rows grade the stellar-mass and IMF budget more than the law.

## Limits

- Paper facts (H₀ = 67.74, Chabrier, Kron photometry) came from WebFetch and are provisional. The paper does not
  define STELLARMASS as surviving mass.
- The paper quotes no stellar-mass bias at log M★ > 11; the median ECLIPSE lens is 11.42 (Salpeter).
- A mass-scale arbitration independent of SED fitting (lens dynamics, for example DESI FastSpecFit dispersions) is
  what would decide between this row's BROKEN and EUC17's HOLDS.

## Files

`FROZEN_CRITERIA.md`, `euc22_fetch.py`, `euc22_fetch.out`, `euc22.py`, `euc22.out`, `euc22_results.json`,
`euc22_per_lens.csv` (2,411 lenses), `euc22_MUTATE_newton.out`, `euc22_MUTATE_newton_results.json`. Raw TAP replies
are in `_external_data/euc22/raw/` (26 files, 0.73 MB, `MANIFEST.csv`), untracked.

    python3 -I euc22_fetch.py --data-dir <ECLIPSE dir> --raw-dir <raw dir>
    python3 -I euc22.py --data-dir <ECLIPSE dir> --raw-dir <raw dir>                        # exits 0
    EUC22_MUTATE=newton python3 -I euc22.py --data-dir <ECLIPSE dir> --raw-dir <raw dir>    # exits 1
