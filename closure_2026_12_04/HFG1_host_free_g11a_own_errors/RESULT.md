# HFG1 result: G11a FAILS around host-free lenses even with the measurement's own errors; isolation has converged

**Words, per footing:**
- **canonical:** FAILS AROUND HOST-FREE LENSES; ISOLATION CONVERGED.
- **alt:** FAILS (FRAGILE: F1 additive, own covariance reads PASSES) AROUND HOST-FREE LENSES; ISOLATION CONVERGED.
  This is the word exactly as `hfg1.out` and `hfg1.json` print it. F1 is KSY1's additive data form graded with this
  lane's own covariance.

**No recommendation.** The rule (criteria, section 4) needs W-A to read PASSES and not be FRAGILE. Neither footing
qualifies.

**Record.**
- **Criteria:** `FROZEN_CRITERIA.md`, origin a002f8b038, committed alone first. Code 3c840723c2 (local), committed
  before the run.
- **Ask and status:** the owner typed "keep pushing the theory forward" in this session's chat. POST HOC, not blind.
- **Checks:** all pass.
- **Departures:** D1-D10 in `DEPARTURES.md`. An independent Opus review judged the script faithful.
- **Files:**
  - `hfg1.py` -> `hfg1.out` / `hfg1.json` (log `run_hfg1.txt`, 344 s);
  - the information script `hfg1_info_model.py` (D10).

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Cold dark energy is a gravitating field
component, never a particle. No download. G11a's frozen word on B21's sample (FAILS / FAILS) is unchanged. Adopts
nothing.

## W-A: G11a on the 40,667 host-free lenses (dmin >= 230), own data form and own covariance

**What the own form is.** The record's re-measured profile, put on B21's amplitude by W10's inner profile. Its
covariance is B21's correlation matrix with the 50-patch jackknife variances. The CENTRAL corner is R6cX. Values are
log A = log10 (data / model), with the deviation in sigma.

| | 0.08-0.13 | 0.15-0.25 | 0.28-0.45 | 0.5-1.1 | 1.3-2.7 Mpc | chi^2 / 48 | grade |
|---|---|---|---|---|---|---|---|
| canonical | **+0.109 (2.6 s)** | -0.001 | -0.005 | +0.034 (0.8 s) | +0.030 (0.5 s) | **83.0, p 0.0013** | FAILS |
| alt | +0.068 (1.7 s) | -0.023 | -0.014 | +0.031 (0.7 s) | +0.029 (0.5 s) | **79.7, p 0.0027** | FAILS |
| KSY1's reading, canonical | +0.102 (2.6 s) | +0.023 | -0.007 | +0.010 | +0.017 | 96.7, p 4e-5 | FAILS |
| KSY1's reading, alt | +0.060 | +0.001 | -0.016 | +0.007 | +0.015 | 93.1, p 1e-4 | FAILS |

KSY1's reading uses the additive form with KSY1's covariance. KA-HF reproduces it exactly.

**What fails, and on which footing.**
- **canonical:** the innermost group (2.6 sigma) and the chi^2.
- **alt:** the chi^2 alone.
- In both, the FAVOURABLE corner fails the chi^2 too (98.7 / 98.6).

**Fragility.**
- Variants m and p read FAILS on both footings.
- The per-group jackknife covariance (F2) reads FAILS on both.
- The additive data form with the own covariance (F1) reads FAILS on canonical: the innermost group is +0.098 at
  2.3 sigma, and the chi^2 is 66.7, p 0.038. On alt it reads **PASSES**: chi^2 63.6, p 0.065, every group within
  1.4 sigma. That is the FRAGILE mark.

**The measurement's own errors help, but not enough.**
- The record's jackknife sigma is 1.11-1.21 times B21's per group on W10.
- It lowers the host-free chi^2 from 96.7 / 93.1 to 83.0 / 79.7.
- Every outer group passes, as in KSY1.

## W-B: isolation has converged

| set | lenses | Delta G1M vs HF230 | Delta G3M (information) | its own G11a (information) |
|---|---|---|---|---|
| HF345 (dmin >= 345) | 26,826 | +0.011 +- 0.025 / +0.011 | +0.034 +- 0.044 | PASSES / PASSES (chi^2 45.6 / 44.2) |
| HF460 (dmin >= 460) | 19,347 | -0.009 +- 0.039 / -0.010 | +0.039 +- 0.063 | PASSES / PASSES (chi^2 49.3 / 47.8) |

Values are canonical / alt. The sigmas come from the joint patch jackknife, with the models fixed.

- Deepening the host window from 230 to 345 and then 460 Mpc does not move the 0.5-1.1 Mpc reading. If hosts leaked
  through photo-z errors beyond 230 Mpc, it would keep falling. It does not. **CONVERGED on both footings.**
- **The stricter sets pass G11a outright, and that is not a pass of form B.**
  - They are not the frozen sample. They hold 66 % and 48 % of HF230's lenses, so their errors are wider.
  - They are read after the primary failed. A pass found on a noisier subset after the registered sample has failed
    is information, not a result.

## Twins and checks

| check | result |
|---|---|
| KA-sets | 40,667 / 26,826 / 19,347; nested by construction (D4) |
| KA-recount | ISO1's counting code reproduces `sls1_nb.npz` on HF230, key by key |
| KA-ISO | W10 chi^2 199.1117588282 / 195.8266541520, exactly |
| KA-HF | KSY1's additive reading reproduced to 0 (chi^2 96.7178527310 / 93.1236319832) |
| KRR1 KA1-KA5 | all four builds pass (D9) |
| calibration twin | 0.775 / 0.775 of 400 planted truths pass (>= 0.70); low power (D3) |
| bite twin | W10's 0.185 dex gap planted at 0.5-1.1 Mpc fails 1.000 / 1.000 (>= 0.90) |
| half-split null | +0.000 +- 0.085 / -0.000 +- 0.086 |
| second route on sigma | patch bootstrap / jackknife, median 1.002 |

## Information (sets no word)

**Where the host-free chi^2 sits (own covariance).**
- Each of the four mass bins carries 17-22.
- By radius group: 0.5-1.1 Mpc 30.6, 1.3-2.7 Mpc 23.0, 0.28-0.45 Mpc 13.5, 0.08-0.13 Mpc 10.1 / 6.2.
- The outer groups' mean amplitudes pass. So the misfit there is scatter from point to point and from bin to bin
  around the fitted amplitude, not an offset of the level.
- The "KSY1 cov" column of `hfg1.out` pairs KSY1's covariance with KSY1's additive data (D6).

**W10 on the own form.**
- canonical: 0.5-1.1 Mpc +0.192 (7.3 sigma), 1.3-2.7 Mpc +0.278, chi^2 199.4, FAILS.
- alt: +0.189, +0.277, chi^2 195.2, FAILS.
- Beside them, KSY1's T3 (jackknife-scaled B21 errors): +0.193 / +0.189 at 0.5-1.1 Mpc, FAILS WITH JACKKNIFE ERRORS
  (D7).

**How much of KSY1's host-free drop is the model** (D10, `hfg1_info_model.out`). KSY1's Delta of -0.179 dex at
0.5-1.1 Mpc splits into:

| part | canonical | alt |
|---|---|---|
| the data | -0.145 | -0.145 |
| the model | -0.034 | -0.034 |
| total | -0.179 | -0.179 |

- About 19 % of the drop is the host-free model rising. The rest is the data falling. KSY1 printed the model's share
  as about 0.05; this is the measured value.
- **The neighbour term a1 under FBR1 A2's convention:**
  - At 0.5-1.1 Mpc it raises the host-free model by 0.023 dex, against 0.002 on W10. The remaining 0.013 or so comes
    from the lens terms, which differ only through the lens masses: host-free is 60 % bin 4, W10 25 %.
  - **At 1.3-2.7 Mpc it raises the host-free model by 0.136 dex** (additive form), against 0.012 on W10.
  - Host-free lenses carry a deficit of neighbours in projection: -2.14e11 Msun of excess baryons per lens (ISO1,
    section 4). A2 gives deficit neighbours inside r_ta their baryons only, and those outside it their own layouts.
  - So **host-free's agreement beyond 1.3 Mpc rests mostly on how that convention treats a deficit of chance
    projections.** No known answer covers that (KSY1 D4).

## What this says, with the caveats the lead relayed

1. **Form B does not pass G11a around host-free lenses with the measurement's own errors.**
   - The 0.5-1.1 and 1.3-2.7 Mpc groups pass on both footings.
   - The chi^2 fails on both. The innermost group fails on canonical (+0.11 dex, 2.6 sigma).
   - So the registered failure on B21's sample does not become a pass when the isolation is cleaned and the errors are
     the measurement's own.
2. **The host-free reading is stable as the host window deepens.** That speaks against hosts leaking in beyond
   230 Mpc as the reason the 0.5-1.1 Mpc gap closes there. It does not address the selection on projected environment
   at 230 Mpc itself (item 3).
3. **Host-free is a selection on projected environment, not a tighter step of W10's ladder.**
   - 24,141 of its 40,667 lenses are not in f30.
   - It keeps 5.5 % of bin 1 and 54 % of bin 4.
   - A lower outer signal around such lenses can follow from emptier sight lines in any gravity model. The model
     carries that only through a1, and at 1.3-2.7 Mpc a1 is most of the model's difference (above).
   - So HFG1 does not separate three readings of the 0.5-1.1 Mpc gap on B21's sample: leaked satellites, a shortfall
     of the harness for hosted lenses, or the selection on emptier sight lines.
4. **What remains for form B around clean lenses is the chi^2 and, on canonical, the innermost group.** Both are inside
   0.45 Mpc or are scatter around passing amplitudes. They are not the outer gap.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
