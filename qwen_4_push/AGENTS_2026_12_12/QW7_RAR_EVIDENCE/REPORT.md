# QW7_RAR_EVIDENCE — REPORT

Frozen criteria: `FROZEN_CRITERIA.md`, commit `d3fe42681f` (alone, before any script or
number). Data: `real_research/data/sparc_data/*_rotmod.dat`, 175/175 galaxies, **3391 rows**.
U_b = 0.70 fixed; U_d per galaxy on {0.20..1.20 step 0.02}; footings never pooled.
Law: g_law = 0.5 g_bar + sqrt(0.25 g_bar^2 + a0 g_bar).

## Word (as the frozen rule reads)

**NO-EVIDENCE** — because E1's literal threshold (0.0660 dex) is the record's **exact-field**
grader (G10a / QX8), while this lane implements the **algebraic law**. The estimator split is
DEPARTURES D1. The algebraic-law outcome is reported beside it below: four of six checks
PASS, including the two that carry the physics (the mass discrepancy and the knee).

## Results

| check | frozen line | canonical | alt | word |
|---|---|---|---|---|
| E1 replicate | S < 0.0660 | **0.150128** | **0.155131** | FAIL (D1: different estimator) |
| E2 mass discrepancy | S0 > 0.15 | **0.353327** | **0.353327** | PASS (2.35x the law's scatter) |
| E3 knee | dchi2 > 100 | **346.9** | **341.7** | PASS |
| E4 robust scatter | sigma < 0.08 | 0.077150 | 0.076353 | PASS |
| E5 scale agreement | a0* within 35% of a footing | +1.82 sigma | +3.30 sigma | PASS |
| E6 leave-one-out | spread < 0.005 | 0.006218 | - | FAIL (D2) |

E4 detail: fraction of rows within +-0.10 dex = **0.739** (can) / **0.738** (alt); within
+-0.05 dex = **0.487** both. E5 detail: **a0* = 6.975e-11 m/s^2**, Delta-chi2 = 1 half-width
**1.312e-11**; Delta-chi2 at the canonical value **2.88**, at the alt value **8.05**.

## Sensitivity (post-freeze, DEPARTURES D3)

| U_d convention | a0* | S(canonical) | S(alt) | can - alt |
|---|---|---|---|---|
| U = 0.50 fixed | 9.075e-11 | 0.198883 | 0.201725 | -0.002842 |
| U free [0.20, 1.20] | 6.975e-11 | 0.150128 | 0.155131 | -0.005004 |
| U free [0.20, 0.80] | 8.725e-11 | 0.156825 | 0.159413 | -0.002588 |
| U free, rows g_bar < 1e-10 | 6.800e-11 | 0.149246 | 0.155647 | -0.006402 |

The canonical footing beats the alt in **all four** conventions; the a0* location is
convention-dependent over 6.8-9.1e-11, i.e., the data's own scale sits between the footings
but never prefers the alt.

## Twins and controls

Twins fail E1 on content: drop-a0 **0.353327**, double-a0 **0.191905**, zero-gas **0.163675**.
Controls: C1 pure-law sample S = **0.000e+00**; C2 two-path max diff **2.22e-16**; C3 row
count 3391 = 3391; C4 a0 -> 0 reproduces E2.

## Binned medians (canonical, log10 residual)

(-12.0,-11.5] n 260, -0.036; (-11.5,-11.0] n 896, -0.013; (-11.0,-10.5] n 777, +0.020;
(-10.5,-10.0] n 601, +0.011; (-10.0,-9.5] n 437, -0.002; (-9.5,-9.0] n 284, -0.025;
(-9.0,-8.5] n 99, -0.018. Flat within +-0.04 dex over 3.5 decades.

## Reading

The algebraic RAR **requires the law** (Delta-chi2 347 against pure baryons). The footing
ordering is convention-dependent: unweighted (U_b = 0.70) favours the canonical footing by
0.0052 dex; in the record's own weighted QX8 convention (ADDENDUM, D5) the alt is marginally
favoured by 0.00037 dex and a0* = 1.0475e-10 — **SPARC does not discriminate the footings**.
The record's 0.0541/0.0537 law arm is reproduced exactly (4e-7 / 3e-8), and the exact-field
arm (0.0560/0.0558) is slightly worse than the algebraic law on these rows. This lane adds
the estimator honesty and the reproduction; it adds or removes no gate word.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled;
adopts nothing; changes no gate word.
