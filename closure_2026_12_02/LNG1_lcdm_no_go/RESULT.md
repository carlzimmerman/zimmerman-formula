# LNG1 RESULT (2026-12-02): RAR low-acceleration slope. LCDM reads TENSION (consistent): z_local +1.47, z_glob 0.12. Form B PASSES on both footings

Criteria: FROZEN_CRITERIA.md, committed alone (local 61edd60692, origin 9dcbd31e2c) before any script existed.
Script: `lng1_rar_slope.py`; output `lng1.out`, `lng1_results.json` (about 6 min). kappa = 1/2 FITTED. Footings never
pooled. Adopts nothing. No scorecard change.

## Primary (SPARC, 163 galaxies, Q <= 2, Upsilon 0.5 / 0.7, g_bar < 1e-11)

Data: S = 0.6046, sigma_boot 0.0709, sigma_nuis 0.0508 (Upsilon, distance, inclination). Data RAR rms R = 0.0994.

| model | median S | R (rms, dex) | sigma | z | escape? |
|---|---|---|---|---|---|
| Moster + NFW (DMO) | 0.410 | 0.207 | 0.096 | -2.03 | no (fails scatter) |
| **Moster + DC14** | **0.756** | **0.120** | 0.104 | **+1.47** | **YES** |
| Moster + coreNFW | 0.535 | 0.209 | 0.096 | -0.72 | no (fails scatter) |
| Behroozi + NFW | 0.470 | 0.322 | 0.098 | -1.37 | no |
| Behroozi + DC14 | 0.758 | 0.282 | 0.104 | +1.46 | no (fails scatter) |
| Behroozi + coreNFW | 0.601 | 0.360 | 0.099 | -0.04 | no (fails scatter) |
| form B canonical (nu_mono / P2) | 0.567 / 0.539 | 0.017 / 0.022 | 0.092 | -0.41 / -0.71 | PASSES |
| form B alt (nu_mono / P2) | 0.560 / 0.537 | 0.017 / 0.022 | 0.094 | -0.47 / -0.73 | PASSES |

After the escapes, the best LCDM recipe is Moster + DC14, the only one passing the scatter clause: z_local +1.47.
Look-elsewhere over 15 tensions gives z_glob 0.12. **Word: TENSION (consistent).** No variant changes it, so it is not
FRAGILE:

| variant | z_local |
|---|---|
| V1 Q <= 1 | +1.41 |
| V2 threshold 5e-12 | +1.37 |
| V3 threshold 2e-11 | +1.92 |
| V4 Upsilon_disk 0.4 | +1.20 |
| V5 Upsilon_disk 0.6 | +1.71 |

Form B PASSES on both footings in every variant, |z| <= 0.91.

## Controls and twins (all PASS)

- K1: data S 0.6046, R 0.0994.
- K2: M + NFW 0.410, against 0.401.
- K3: M + DC14 0.756, against 0.754.
- K4: coreNFW with n = 0 equals NFW exactly.
- T1 null twin: a DC14 mock scored as data reads z +0.46.
- T2 detection twin: a form-B mock scored as data reads form B z -0.60, and it puts LCDM DC14 at +2.23, so the test
  has some power.

## Reading

- **The slope does not have the power to be a no-go.** Data-side errors alone are about 0.087 in S, after galaxy
  sampling and Upsilon / distance / inclination. DC14 sits 0.15 above the data, and form B 0.04 below it. The 2.7
  sigma read from mock spread alone (SURVEY row 7) drops to 1.5 sigma once the data's own errors count.
- **What is stronger is the joint (slope, scatter).** Five of the six published recipes fail the RAR's tightness
  (R 0.21-0.36 against 0.099 + 0.05). The one that passes, DC14 with Moster, overshoots the slope by 1.5 sigma.
  That joint is reported, not frozen as a statistic, so it is information only. A frozen joint test would be a new lane.
- **Form B** reproduces the slope with no halo freedom. Its mock rms 0.017 is below the data's 0.099 because the mocks
  carry no Upsilon or distance scatter. The slope test does not grade that.

## Disclosure

A smoke run (`--fast`: 40 mocks, 100 bootstraps, 50 nuisances; `lng1_FAST.out`) ran before the frozen run. It exposed
an overflow in the Behroozi relation at low mass. The fix is `exp(min(10^-x, 700))`, a code fix with no criteria change.
The smoke and frozen runs agree in word. Nothing in the criteria was changed after the smoke run.
