# MIR1 sealed prediction: the distance of AGC 242019 at which form B fits its resolved rotation curve

Sealed 2026-11-19, before any TRGB / SBF / Cepheid distance of AGC 242019 is published (none was found as of this date;
UDL1 census). Rules: FROZEN_CRITERIA.md part B (sha256 511563884026aecf62fd9ba69e25b7d021dc8f2479196d01245a09c00ecb18d0,
frozen 14:07 EST before any fit). Code: `agc242019.py`; output: `agc242019.out`, `agc242019.json`.
Adopts nothing. kappa = 1/2 FITTED; not theory closed. Cold dark energy is a gravitating field component, never a particle.
Footings never pooled.

## Inputs (Shi+2021, arXiv 2101.01282, ring table, read from the arXiv source)

Seven HI rings, R = 0.67-8.75 kpc at D0 = 30.8 Mpc, i = 70-73 deg per ring. Fitted speed: V_circ_obs (Shi's
asymmetric-drift-corrected values). Baryons: Shi's V_gas (He x 1.36, rescaled to the record's 1.33) and V_star at
Upsilon_3.6 = 0.6 (rescaled to Upsilon). At D = f D0 the rings move to f R and V_bar^2 scales by f, so g_N on each ring is
fixed and the law's V_pred scales as sqrt(f). Corners: Upsilon_3.6 {0.2, 0.5, 0.8}, e_act {0, 0.01, 0.05} a0 (actual-field
reading), inclination offset {-3, 0, +3} deg.

## The sealed numbers

| law | D at central corner (Delta chi^2 = 1) | chi^2_min / dof | SEALED WINDOW [D_lo, D_hi] |
|---|---|---|---|
| form B canonical (a0 9.36e-11) | **14.47 [13.85, 15.10] Mpc** | 18.35 / 6 = 3.06 | **[12.32, 17.46] Mpc** |
| form B alt (a0 1.131e-10) | **13.24 [12.68, 13.81] Mpc** | 18.2 / 6 = 3.04 | **[11.28, 16.03] Mpc** |
| MOND twin (a0 1.2e-10) | 12.88 [12.33, 13.44] Mpc | 18.18 / 6 = 3.03 | [10.97, 15.61] Mpc |
| Newton twin | no fit below 50 Mpc (grid edge; chi^2 / dof 51) | | |

The shape test is marginal: chi^2 / dof is just above the frozen value of 3 for both footings. Under the frozen wording
the seal is "best fit, poor shape". The misfit is the innermost ring, observed above the law by 4.5 km/s at 0.67 kpc, and
the two outer rings, below it by 2-3 km/s. The fit at the Hubble-flow distance is much worse: at D = 30.8 Mpc the central
form B curve sits at a median log10(V_obs / V_pred) of -0.155 dex (canonical) and -0.175 (alt).
Known-answer gate: the MOND twin lands at 12.9 Mpc, which matches Lelli 2024's 12.5 +- 0.6 within the frozen +-2 Mpc
(that source is provisional).
Reported variants (central corner): Shi's Upsilon 0.6 gives canonical 14.04 / alt 12.85; V_rot without asymmetric drift
gives 13.48 / 12.33; He 1.36 gives 14.35 / 13.13; outer five rings only give 14.07 / 12.88; the four Halpha points alone
give 16.24 / 14.85.

## How likely an independent distance is to land there

p(D) ∝ D^2 exp(-(V_f - H0 D)^2 / 2 sigma_v^2). AGC 242019 lies 32.4 deg from M87, at l = 351.0, b = +54.5.

| distance model | P(canonical window) | P(alt window) |
|---|---|---|
| central: Shi's Mould-corrected 2237 km/s, H0 70, sigma_v 250 | 6.6e-6 | 9.3e-7 |
| range over 18 flow models (Mould / LG / CMB frames, H0 70 / 73, sigma_v 150 / 250 / 400) | 1.9e-12 to 3.4e-2 | 1.3e-14 to 1.8e-2 |
| Lelli 2024's deliberately broad Gaussian, 30.8 +- 7.7 | 3.3e-2 | 2.2e-2 |

The largest values come from the Local Group frame (1784 km/s) with sigma_v = 400 km/s. Read plainly, a flow-based
distance puts the window at a probability of a few percent at most and about 1e-5 in the central model. The Gaussian
model is not reliable in the tails: this region has the Virgo-III filament and Virgo infall, and the flow distance is not
single-valued there (Lelli). The CosmicFlows-4 calculator now needs an account and was not used.

## Frozen grading rule (for a TRGB, SBF or Cepheid distance D_T +- sigma_T, with stat and sys in quadrature; BTFR- or flow-based distances do not count)

Per footing, with the sealed window [D_lo, D_hi]:
- **PASSES** if D_lo - sigma_T <= D_T <= D_hi + sigma_T;
- **FAILS** if D_T > D_hi + 2 sigma_T or D_T < D_lo - 2 sigma_T;
- **NO VERDICT** otherwise.
Both footings must give the same word, otherwise NO VERDICT (FOOTING). Reported beside the word, not graded: the form B
curve residual, median log10(V_obs / V_pred) over the seven HI rings at D_T, central corner, re-run with `agc242019.py`
unchanged.
Worked example: a TRGB at 30 +- 1.5 Mpc FAILS both footings by about 8 sigma_T. AGC 242019 would then be a
high-inclination object, with a resolved curve and an independent distance, that sits below form B by about 0.16 dex in
V. That makes it the cleanest single-object low on record.

kappa = 1/2 FITTED; not theory closed. Adopts nothing.
