# MWD1 RESULT: Gaia DR4 does not decide the Milky Way between form B and the predicted halo with design B; the distance scale beyond about 13 kpc is the reason

**Canonical: NO VERDICT (DISTANCE SCALE); as computed: LEVEL (Delta -0.43), FRAGILE. Alt: NO VERDICT (DISTANCE
SCALE); as computed: LEVEL (Delta +1.62), not FRAGILE. Self-built only.**

- Every word line: G1 as frozen: FAIL; G1' (Amendment A2): FAIL; G2 as frozen: FAIL; G2' (Amendment A1): PASS.
- Self-built only; not blind to SB1's curve. The expected word was LEVEL (preference chance about 0.14-0.18).
- kappa = 1/2 and the share 5.41 FITTED; footings never pooled; not theory closed. Nothing here says the data favour
  either model. Adopts nothing. Nothing is deposited.

Written 2026-12-04 by the MWD1 session from `run/score.out` (mwd1_run.py sha256 15bcd2eb553b75b9; FROZEN_CRITERIA.md
44fc61c4...afaf; Amendment A1 2865f411...534f; Amendment A2 6e91bdd3...9f1f; DEPARTURES C1-C9 and D1-D7).

## 1. The words (criteria section 8)

The scorers are LFL1 and MWB1, unchanged. The primary file, `run/mwd1_dr4_mwb1.json` (sha256 dea509dc7010449c), is
scored once by each. It has 36 bins from 6.25 to 24.65 kpc, R0 8.178 kpc and norm_frac 0.0160.

| footing | chi2 form B (s) | chi2 predicted halo, M200 0.85 / 1.01 / 1.17 / 1.38e12 | Delta | LFL1 vector | as reported |
|---|---|---|---|---|---|
| canonical | 12.70 (1.036) | 17.75 / 13.59 / **12.27** / 13.34 | -0.43 | LEVEL | NO VERDICT (DISTANCE SCALE); as computed: LEVEL; FRAGILE |
| alt | 10.65 (0.983) | 17.75 / 13.59 / **12.27** / 13.34 | +1.62 | LEVEL | NO VERDICT (DISTANCE SCALE); as computed: LEVEL; not FRAGILE |

- **Fitted parameters.** Form B and the predicted halo are each fitted to no rotation curve. Both minimise the same
  census baryon scale s over 0.895-1.105, and the halo takes the best of four preset masses. MWB1's NFW, with two
  parameters fitted to DR3, reads chi2 10.66 as information.
- **Scalar rows (LFL1), both footings LEVEL.**
  - P2_Vc_R0: 229.8 +- 4.2 km/s. Form B 217.6-234.7 (canonical) / 222.9-240.0 (alt); halo 228.7-251.2.
  - P2_V20: 200.7 +- 5.1 km/s. Form B 193.9-204.8 / 200.9-212.0; halo 198.6-219.1.
- **MWB1's rows:** NOT DIAGNOSTIC on every row and both footings.
- **FRAGILE (19 bracket files, each scored at no weight).**
  - Canonical is FRAGILE through one file: the DR4 `distance_gspphot` bracket reads **PREDICTED HALO PREFERRED
    (Delta -11.24)**.
  - Every other canonical bracket reads LEVEL. The next largest is wedge +-45 deg at Delta -6.20.
  - Every alt bracket reads LEVEL, Delta -3.54 to +2.92.
  - The random-errors-only variant reads LEVEL on both footings.
- **A third-party DR4 curve:** none found in one extended web search (PROVISIONAL), so none is scored.
  - The latest Milky Way review, [arXiv:2608.10189](https://arxiv.org/html/2608.10189), still lists DR4 as upcoming.
  - The DR4 paper on the Local Group, [arXiv:2612.04025](https://arxiv.org/pdf/2612.04025), is about M31, M33 and
    the Clouds.
- **Independent checks.**
  - LFL1, run again by hand on the primary file, prints the same rows.
  - `odds/mwd1_odds.py`'s own chi2 route gives chi2_F 12.695 and halo 12.265 (canonical), equal to LFL1's.
  - V_c(R0) and V_c^2 / R0 were recomputed by hand from the file (229.813 km/s; 2.0929e-10 m/s^2).

## 2. Gates (criteria 6, A1, A2)

| gate | as frozen | as amended (decides) | where |
|---|---|---|---|
| G1 distance scale | **FAIL**: 1.0382 on 1,194,368 stars with DR4 S/N > 10 | **G1' FAIL**: overall 1.0007 (3,275,995 stars), bins 0.1-5 mas in 0.982-1.013, **bin [0, 0.1) mas 1.0872** (531,288 stars) | D5, D7, A2 |
| G2 known answer | **FAIL** (all three truths, as D1 foresaw) | **G2' PASS**: form B, halo and the smooth DR4 shape; bias rule met in every bin, pull sd 0.93-1.00 in every zone | D1, D3, A1 |
| twins | T1 PASS, T2 PASS (1.81-1.93 %), **T3 FAIL** (0.2009 against 0.2 km/s, at the Monte Carlo noise floor 0.11-0.19), T4 PASS | no word prefix | D6 |
| R1 code path | PASS (SB1's curve reproduced, difference 0) | | |

## 3. Why DR4 cannot decide here (the honest statement the lane was asked for)

1. **The distance scale beyond about 13 kpc is not settled.**
   - G1' fails at the most distant stars.
   - By Galactocentric radius (positions only, `run/g1a_info.out`), Zhang's distances agree with DR4's corrected
     parallaxes to 0-2 % inside 13 kpc. Beyond that they run longer: 4 % at 13-14 kpc, 10 % at 17-18 kpc, 20 % at
     20-21 kpc and 23 % at 21-22 kpc.
   - Part of that may be selection on the noisy Zhang parallax (D7 (ii)), and this lane cannot separate it from a
     real offset (D7 (i)).
   - Either way it is well beyond the +-2 % that section 7's distance bracket assumes. The word is exactly as
     fragile as that.
   - Swapping Zhang's distances for DR4's own GSP-Phot distances lifts the curve by 3-10 km/s at R 15-23 kpc. That
     turns canonical into PREDICTED HALO PREFERRED (-11.24), while alt stays LEVEL (+2.34).
2. **Inside the scored range the 2 % model floor binds, as MAP.md forecast.**
   - Both curves fit 36 bins with chi2 of about 11-13, and |Delta| < 2 on both footings.
   - The forecast ceiling was |Delta| < 2 at the data's own error budget. A word needs |Delta| >= 9.
3. **The curve itself** (`run/curve.out`): V_c is 225 km/s at 6.25 kpc, 230 at 7.7-8.2, 220 at 13.7, 212 at 16.7, 200
   at 20.2 and 186 +- 10 at 24.65 kpc.
   - 569,754 disc giants, 21-61,230 per bin; repair 1's h = 30.9 kpc (bootstrap 16 / 84 %: 24.3 / 33.5).
   - sigma_stat runs from 1.5 to 10.7 km/s per bin. Amendment A1.5 raised the random part in 3 of 36 bins.

## 4. Post hoc odds (information only; worth a bare mention, as MAP.md section 5 says)

From `odds/mwd1_odds.py` on the new file, odds of form B over the halo:

| footing | profile likelihood ratio | Bayes factor, uniform over the four masses | Bayes factor, mass-informed (1.08 +- 0.18 e12) | Bayes factor, 1.17e12 alone |
|---|---|---|---|---|
| canonical | 0.81 | 8.4 | 7.0 | 4.7 |
| alt | 2.25 | 17.1 | 14.2 | 9.6 |

- The Bayes factors exceed the profile ratios because of an Occam factor. Every halo mass takes its best s at the edge
  of the census band (0.895, checked for all four), while form B's sits inside (1.036 / 0.983). The chi2-only versions
  are 4.7 / 13.3.
- They are post hoc and depend on the band and on the mass prior. They sit under a NO VERDICT (DISTANCE SCALE).
- **They decide nothing.**

## 5. V_c(R0), information at no weight (DEPARTURES D4, written before `--curve`)

| R0 (kpc) | frame v_y,sun (km/s) | V_c(R0) (km/s) | V_c^2 / R0 (1e-10 m/s^2) | v_y,sun - V_c(R0) (km/s) |
|---|---|---|---|---|
| 8.178 (scored frame) | 247.30 | **229.81 +- 0.20 (stat) +- 3.44 (syst)** | **2.093 +- 0.004 (stat) +- 0.063 (syst)** | +17.49 |
| 8.122 (coherent R0 run) | 245.61 | 228.19 (same errors) | 2.078 | +17.42 |
| 8.275 (coherent R0 run) | 250.23 | 232.63 (same errors) | 2.119 | +17.61 |

- **Systematic half-ranges at R0** (km/s): v_y 2.75, HNU 1.55, cross term 1.29, distances 0.39, wedge 0.16, h 0.15.
  Statistical errors are linear-interpolated from sigma_rand (0.18 if the two bins are independent).
- **Not a Gaia-only number.** The DR4 stars measure v_y,sun - V_c(R0), about +17.5 km/s in every frame. V_c(R0)
  moves one-for-one with the adopted v_y, which comes from SB1's frame (Sgr A* based).
- **Assumptions:** axisymmetry, steady state, and the section 4 drift terms, each bracketed.
- **For reference only, not a comparison made here:** a centripetal acceleration of 2.668e-10 m/s^2 corresponds to
  V_c = 259.5 km/s at 8.178 kpc.

## 6. What is not done

- No Lean certificate: it is due only before a deposit, and nothing is deposited without the owner.
- Neither D7 reading (a real offset or selection) is tested.
- Repair 2's spherical alignment, HNU and the steady-state assumption stay brackets, not measurements.
