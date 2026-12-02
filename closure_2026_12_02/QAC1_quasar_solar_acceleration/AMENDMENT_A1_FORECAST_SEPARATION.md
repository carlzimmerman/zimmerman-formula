# QAC1 AMENDMENT A1: forecast separation between form B and LCDM's own prediction, frozen before any data

Written 2026-12-02 at the owner's request (relayed by the coordinating session: "i need some crispy differentiation"),
committed alone before any DR3 or DR4 quasar proper motion has been read by this lane. It adds a forecast and one
secondary label; it changes nothing in FROZEN_CRITERIA.md (sections 1-7 stand as committed at 1ab246e289). Numbers from
`qac1_forecast.py` / `.out` / `.json` (frozen record code only). kappa = 1/2 FITTED. Footings never pooled. Adopts nothing.

## 1. Expected DR4 error

Klioner et al. 2021 quote 0.35 microarcsec/yr on 34 months of data; proper-motion errors scale as T^-1.5, so 66 months
give about 0.13 microarcsec/yr, sigma_stat(g_R) about 0.060e-10 m/s^2. With the frozen 4 % model floor
(0.088e-10) the expected total is **0.106e-10 m/s^2**. The l_max and magnitude terms are not forecast (zero assumed),
so the real error can only be larger.

## 2. Forecast separation, component by component (stated plainly)

| Component | Form B | LCDM predicted halo | Separation |
|---|---|---|---|
| g_R, band against band (the frozen headline rule) | canonical 1.889-2.199, alt 1.982-2.299 e-10 | 2.087-2.519 e-10 | **0: the bands overlap** on both footings |
| g_R at matched baryon scale s, over the four masses | per s | per s and mass | canonical **1.9 to 3.0 sigma**; alt **1.0 to 2.1 sigma** (stat only, no floor: 3.3-5.4 / 1.8-3.7) |
| g_R / g_N(R0) with g_N from the same baryon model | 1.63-1.67 (canonical) | 1.80-1.94 | the same as matched-s g_R: g_N is not measured by the glide, so dividing by the model's own g_N cancels nothing the matched-s row does not already cancel |
| a_z (vertical, Sun 20.8 pc above the plane) | about -3.8e-12 | the predicted halo is spherical; its a_z differs from form B's by well under 1e-12 | **below 0.1 sigma**: the whole signal (about 0.04e-10) is smaller than sigma_stat |
| g_phi (azimuthal) | 0 (axisymmetric) | 0 (axisymmetric) | **0** |

Plainly: **the glide cannot separate form B from LCDM's own prediction crisply.** The headline band rule has zero
forecast separation because the baryon scale s and LCDM's mass freedom make the two bands overlap. At matched baryons
the gap is at most 3.0 sigma on the canonical footing (with the heaviest halo) and at most 2.1 sigma on the alt
footing. The vertical and azimuthal components separate nothing. A labelled preference from the band rule is reachable
only in the tails (canonical: FORM B PREFERRED needs g_R in about 1.68-1.77e-10, PREDICTED HALO PREFERRED needs
g_R above about 2.52e-10). The published EDR3 value (2.32 +- 0.16e-10) sits in the overlap.

## 3. The headline (most separating) combination, and its label words, frozen

The component that separates most is **g_R at the central baryon scale (s = 1)**, matched between the two models (the
reading LFL1 also printed as "at the central baryons"). Secondary label, per footing, never pooled, with sigma =
sigma_total of section 4 of the criteria, at R0 = 8.122 and each R0 of the set (V^2/R0):

- **B PREFERRED** if |m - g_B(s = 1)| <= 2 sigma and |m - g_L(s = 1, M)| >= 3 sigma for all four masses M;
- **LCDM PREFERRED** if |m - g_L(s = 1, M)| <= 2 sigma for at least one M and |m - g_B(s = 1)| >= 3 sigma;
- **LEVEL** otherwise; and "(R0 dependent)" if the word changes over the R0 set.

Values at s = 1, R0 = 8.122: form B canonical V 226.4 km/s, alt 231.7; LCDM 237.5 / 239.4 / 241.0 / 242.9 km/s for
M200 = 0.85 / 1.01 / 1.17 / 1.38e12. This label is secondary to the band rule of section 5 (which keeps the baryon
scale free, as every registered Milky Way row does) and never replaces it. Expected outcome stated before data: LEVEL on
the alt footing whatever g_R is within the bands (max forecast separation 2.1 sigma < 3); a word other than LEVEL is
possible on the canonical footing only.
