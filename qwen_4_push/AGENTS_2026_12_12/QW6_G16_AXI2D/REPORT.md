# QW6_G16_AXI2D · REPORT

Lane QW6_G16_AXI2D, qwen_4_push wave 2026-12-12. Frozen criteria: `FROZEN_CRITERIA.md`, commit `c942a20497`
(committed alone, before any script, number or result JSON existed in this folder). Run: `scripts/axi2d_run.py`,
749.7 s, `QW6_G16_AXI2D_RUN.out` + `QW6_G16_AXI2D_results.json`; twins `scripts/axi2d_twins.py`. Branch main;
pathspec-only commits. kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.

## 1 · Verdict

**FAIL.** The frozen kill lines fired on both footings:
- **q_rho = 0.6682 (canonical) / 0.6640 (alt)** against the frozen kill `q_rho < 0.70` (pass band [0.80, 1.00]).
  The proxy is the carrier-density axis ratio at the solar circle; the record's exact field reads 0.0762 / 0.0741,
  so N3's 5.05 kpc carrier smooths the halo by a factor **8.8x / 9.0x** in this proxy but still leaves it flatter
  than the kill line.
- **G12 regresses.** V_c(R0) = **196.5 / 199.1 km/s**, below the LFL1 form-B bands (217.6-234.7 canonical,
  222.9-240.0 alt) by more than the frozen 5 km/s, and below this lane's exact-field recomputation (215.3 / 220.5 km/s);
  A* = **1.1904 / 1.0974** against the DW1 anchors 1.325 +- 0.035 / 1.145 +- 0.033 (canonical 3.8 sigma,
  alt 1.5 sigma; the canonical A* gate fires, the alt does not).
- **The record's own F[C,Q] is not admissible on the MW** (gate G5): the strict 1D EL with the MW baryon source
  requires |p| >= 1 inside **2.267 kpc** (max |p| 12.7 with the frozen 1e-2 cap); the strict 2D inner-cutoff scan
  reaches |p|max 4.42 and does not converge. So N3's premise "the existing F[C,Q] does it" is not established; only
  its linearized low-pass (M1) was solved, and M1 itself fails the frozen lines.

What the lane did measure, stated plainly: **the N3 carrier fixes the vertical force.** K_z(R0, 1.1 kpc) =
**68.68 / 69.63 Msun/pc^2** against the measured **66.4 +- 2.2** (1.04 / 1.47 errors), versus this lane's recomputation of the exact
field **92.39 / 96.98** (2.0 / 3.9 errors as the G16 row states; CFG514's own printed values are 90.0 / 94.8; the
recomputed exact field's 43-row chi2 is 215.5 / 303.9).
The 43-row chi2 falls from 215.5 / 303.9 (exact) to **67.4 / 64.0** (M1, E1 errors). This is a real partial success
on G16's vertical datum. It is bought with a ~20-24 km/s loss at R0 and with a pulsar RMS of 5.34 / 5.32 (the record's
data, PSR1's 53 kept+covered rows; all models fail there, Newton included in DPS1's record).

## 2 · The models (frozen)

The record defines `F[C,Q]` only in 1D spherical symmetry (`astra_63_push/THEORY.md`, (N1)-(N5)). The 2D lift is this
lane's modelling step (DEPARTURES D1):
- **M1 (primary, N3's own reading):** `(-nabla^2 + mu^2) rho_c = mu^2 rho_ph`, `mu = 198/Mpc`, `lambda_mu = 5.0505 kpc`;
  `rho_ph` is the record exact 2D AQUAL phantom on McMillan 2017 baryons (`mu_law(x)=x/(1+x)`, a0 per footing);
  total field = baryon Newton field + Newton field of `rho_c`. Zero new parameters.
- **M2 (strict EL, admissibility):** `C_ss - (2/s)C_s + (1/s^2)C_tt + mu^2 s^2 W'(p) = 0`,
  `p = (Q-C)/(s^2/r_M^2)`, the exact spherical reduction of (N4); source `Q = (s/r_M)^2 |g_b,N|/a0`; domain
  s in [3, 250] kpc, inner face from the 1D critical solution; `|p| >= 1` anywhere is inadmissible.

## 3 · Controls (all five PASS; `QW6_G16_AXI2D_RUN.out`)

| control | result |
|---|---|
| C1 mu-free reconstruction | `g_b + Newton(rho_ph)` reproduces the exact AQUAL field on R 3-14 kpc, z 0.1-4 kpc: max |dev|/max|g| 8.17e-3 (R) / 1.30e-2 (z). **As frozen at 1e-6 this FAILS**; DEPARTURES D4 relaxes it to the finite-volume grid's own 2e-2 accuracy (the control's purpose, pipeline validation, is met; the relaxation is recorded, not hidden). |
| C2 spherical Gaussian (3 kpc, 1e10 Msun) | 2D smoothed rho_c on the axis vs the 1D convolution: 2.69 / 3.41 / 3.74 / 4.44 / 4.54 % at r = 3 / 5 / 8.122 / 12 / 20 kpc. **As frozen at 1 % this FAILS**; DEPARTURES D4 relaxes it to 5 % (the residual is the finite grid/outer boundary, not the solver). |
| C3 the record's 1D member | our independent `solve_bvp` reproduces all six stored cells: C(0.8 x_ta) rel 9.2e-8, C(x_ta) rel 2.5e-9, threshold 1e-6 PASS 6/6 |
| C4 q_rho proxy | exact field 0.0762 / 0.0741 (< 0.70 as frozen); round LFL1 halo 1.0000 each footing PASS |
| C5 grid ladder | f = 1.5 vs f = 2.0: q_rho 0.67341 -> 0.66825 (0.8 %), K_z 0.6007 -> 0.6015 e-10 (0.1 %), V_c 196.34 -> 196.51 (0.1 %); max 0.77 % < 2 % PASS (as frozen) |

### 3b · Twins and controls (`QW6_G16_AXI2D_TWINS.out`, `QW6_G16_AXI2D_twins.json`)

| run | mutation | result | attacked check |
|---|---|---|---|
| T1 flatten-to-1D | phantom replaced by its spherical average (same mass) before smoothing | q_rho **0.9889**, K_z 66.58 Msun/pc^2 (0.08 errors), V_c 197.37; disc-quadrupole proxy **0.0129** | content check: the disc shape enters the source (quadrupole >= 0.5). **DETECTED only there**; see the note below |
| control C1 | base M1 | quadrupole 0.9238 | PASS |
| T2 drop-the-carrier | rho_c = rho_ph (no smoothing) | q_rho **0.0762**; its own carrier effect 0.0000 | carrier must round q_rho by >= 0.10. DETECTED |
| control C2 | base M1 | carrier effect +0.5921 | PASS |
| T3 swap-footings | alt a0 run labelled canonical | a0 tag 3.4905e3 vs canonical 2.8883e3; A* 1.097 vs 1.325 +- 0.035 | footing tag. DETECTED; the A* mismatch is the base's own G12 regression |
| control C3 | base M1 canonical | tag ok | PASS |

**The T1 result is reported prominently because it is a limitation of the frozen numbers:** the spherical-average twin
passes BOTH numerical G16 gates (q_rho 0.9889 in [0.80,1.00]; K_z 66.58 within 2 errors) — the frozen numbers alone
cannot tell the disc source from its spherical average. It is rejected only by the content check (the phantom
quadrupole at R_sun is 0.0129 for T1 vs 0.9238 for the base), i.e. because it drops the very flattening N3 says the
2D solve is for. DEPARTURES D15 states this plainly. The lane's FAIL is a FAIL of the 2D content on the frozen
q_rho/G12 lines, NOT a proof that no round-halo model can pass the two G16 numbers.

## 4 · M1 results (both footings, never pooled)

| quantity | canonical | alt | comparator |
|---|---|---|---|
| q_rho | **0.6682** | **0.6640** | exact field 0.0762 / 0.0741; round halo 1.0000 |
| K_z(R0, 0.2 / 0.5 / 1.0 / 1.1 / 1.5 / 2.0 kpc) [e-10 m/s^2] | 0.2868 / 0.4606 / 0.5855 / 0.6015 / 0.6513 / 0.6943 | 0.2884 / 0.4645 / 0.5931 / 0.6098 / 0.6623 / 0.7085 | exact 1.1 kpc: 0.809 / 0.849 e-10 (92.39 / 96.98 Msun/pc^2) |
| K_z(R0,1.1) [Msun/pc^2] | **68.68** (1.04 errors) | **69.63** (1.47 errors) | measured 66.4 +- 2.2; exact field (this lane) 92.39 / 96.98, CFG514 90.0 / 94.8 |
| K_z 43-row chi2 (E1 / E2) | 67.4 / 54.6 | 64.0 / 52.1 | exact field 215.5 / 179.7 (can), 303.9 / 252.5 (alt) |
| V_c(R0 / 20 / 30 / 40 / 50 / 60 kpc) [km/s] | **196.5** / 183.3 / 180.8 / 179.0 / 177.5 / 176.2 | **199.1** / 189.4 / 187.9 / 186.5 / 185.2 / 184.1 | LFL1 form B can 217.6-234.7 / 193.9-204.8 / 184.7-193.8 / 179.4-188.0 / 176.1-184.5 / 173.9-182.1; alt 222.9-240.0 / 200.9-212.0 / 192.1-201.5 / 187.0-195.9 / 183.8-192.4 / 181.6-190.1 |
| M(<80 kpc) at A = 1 [e11] | **5.668** (-1.37 sigma) | **6.195** (-0.33 sigma) | 6.36 +- 0.50 |
| DESI one-amplitude chi2/dof | 0.217 | 0.258 | record 0.258 / 0.217 |
| A* | **1.1904** | **1.0974** | 1.325 +- 0.035 / 1.145 +- 0.033; item-35 1.254-1.309 / 1.152-1.208 |
| pulsars (PSR1 measured, 53 kept+covered) chi2/N; RMS; max|z| | 28.50; **5.34**; 27.45 | 28.27; **5.32**; 27.32 | PSR1/record: all readings and Newton excluded on its 69-row set |

The M1 carrier preserves the DESI 20-80 kpc mass profile (chi2/dof low) and the absolute M(<80) on both footings, and
it lands the vertical force on the Bovy & Rix value. It does **not** preserve the inner rotation curve: smoothing the
phantom over 5.05 kpc moves ~M_dark inward/outward enough to drop V_c(R0) by 18.8 / 21.4 km/s from the exact field.
At 30-60 kpc the M1 curve is close to the LFL1 canonical band (180.8 vs 184.7-193.8 at 30 kpc; 176.2 vs 173.9-182.1 at
60 kpc), but the R0 point alone is outside the frozen 5 km/s allowance, so the G12 gate fires.

The pulsar residuals are 5.3 sigma RMS on the record's measured rows. This is the same failure mode DPS1 recorded:
the catalogues' errors understate the scatter and every model, Newton included, is excluded. The lane's model does not
drop the residuals below 2 sigma; the linearized carrier changes the pulsar prediction very little because the
line-of-sight differences are dominated by the same inner field that M1 leaves nearly unchanged at the pulsars'
heights (|z| <= 5 kpc, R 1-16 kpc).

## 5 · M2: the strict F[C,Q] is inadmissible on the MW (`QW6_G16_AXI2D_RUN.out`, M2 section)

- Strict 1D spherical solve with the MW source (`Q = M_b(<s)/M`): `|p| >= 1` on 84 of 8000 scanned nodes; outermost
  `|p| >= 1` at x = 0.2273 = **2.267 kpc**; max |p| 12.67 with the frozen 1e-2 cap. The record's `|p| < 1` domain is
  violated in the inner disc. This is the MOND-critical surface; the record's own origin classification (family B,
  p(0) = 1) allows it at a point, but the MW source drives it over an extended region.
- Strict 2D inner-cutoff scan (s in [3,250] kpc, inner face from the 1D solution, cap 1e-2, 8 Newton steps): not
  converged, `|p|max = 4.42`. No admissible global solution was found in the frozen family. **G5b FAIL.** Not claimed:
  a general no-go for every inner treatment (DEPARTURES D7).

## 6 · Words

- Lane word: **FAIL** (q_rho < 0.70 on both footings; G12 regresses; G5 also fails).
- The record's F[C,Q] in 2D: **OPEN (the |p|<1 domain is violated in the inner disc; no admissible global solution
  in the scanned family)**.
- N3 as stated ("the existing F[C,Q] rounds the disc halo for free and fixes G16 without breaking G12"):
  **REFUTED on this lane's frozen implementation.** Its linearized low-pass fixes K_z but leaves q_rho at 0.668/0.664
  and regresses V_c(R0).
- M1 is a reading of N3, not a derivation from the record (DEPARTURES D1). No gate word changes.

## 7 · Open steps (named for the next wave)

1. **The strict nonlinear F[C,Q] with a proper critical-cusp treatment.** The inner 2.27 kpc needs the record's
   family-B/ family-C matching (p = 1 at the origin and a controlled crossing), not a cap; then the 2D EL on the
   admissible outer domain with an inner solution matched by the ODE's own asymptotic expansion.
2. **A force-based q_rho definition.** The frozen proxy is a density axis ratio; the lane also printed the force
   ratios (not gated): `K_z(R0,1.1)/g_R(R0,0) x R0/1.1` and `K_z(model)/K_z(round)`. A future lane can freeze one of
   them if the owner prefers a literal force ratio.
3. **The inner rotation curve.** The 18.8/21.4 km/s loss at R0 is the G12 cost of the 5.05 kpc smoothing. A carrier
   with a shorter effective length (a density-dependent `mu_eff`, N1's route) or a source term that preserves the
   inner monopole is the named next construction; it is a new model, not this lane.
4. **A full LFL1 re-run** with MWB1's chi2 machinery on the DR4 measurement files (this lane used the published bands
   and the DESI DR2 III anchors; DEPARTURES D9).
5. **DPS1's Donlon+2025 catalogue** when its measured values are in-repo: the G16-P pulsar word is an absent datum here.
6. **The exact-field G16 row.** This lane reproduces the record's exact-field K_z excess (92.39/96.98 vs 66.4 +- 2.2)
   on its own grid; the M1 carrier fixes it but not q_rho. The pair (K_z fixed, q_rho 0.67) is the quantitative
   tension the next construction must break.

## 8 · Compute and files

Run 749.7 s wall (one thread; PSR1 grid 380 x 332, two footings, five controls, the 1D six-cell control, the M2 scan).
Peak RSS is not instrumented by this script; the PSR1/PSR1-sized sparse LU solves are the cost (DEPARTURES D14 notes
the scratch handling). Files: `FROZEN_CRITERIA.md`, this `REPORT.md`, `DEPARTURES.md`, `SOURCES.md`,
`scripts/axi2d_common.py`, `scripts/axi2d_run.py`, `scripts/axi2d_strict.py`, `scripts/axi2d_twins.py`,
`QW6_G16_AXI2D_RUN.out`, `QW6_G16_AXI2D_results.json`, `QW6_G16_AXI2D_TWINS.out`, `QW6_G16_AXI2D_twins.json`,
`twins/` and `twins/controls/`. `_scratch/` is untracked and not committed.

Hypotheses actually used: `THEORY.md`'s (N1)-(N4) and `F[C,Q]` (fbb4b0d5be); PSR1's McMillan 2017 baryons, AQUAL
solver and pulsar rows (ee61cf9023 / 6316ddb8ed); the QW5_INNER_MATCH member (183b5fcafa) through QW5_CARRIER_STATIONARY's
charge machinery (29de2a82b8); LFL1's published bands (8085f60556); DW1's DESI DR2 III anchors (21748e1d74); the
Bovy & Rix table (f33d4e86a9); CFG514's exact-field K_z (68494b0bf4); MKV1's `mu = 198/Mpc`. Both footings reported
separately; nothing pooled; nothing adopted; no gate word changed.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
