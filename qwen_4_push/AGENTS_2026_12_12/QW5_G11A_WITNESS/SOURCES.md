# QW5_G11A_WITNESS · SOURCES

Every record file read by this lane, with its commit pin (`git log -1` on the path at the
time of writing). Read-only everywhere; nothing outside this lane's folder was written.

## Governing briefs

| file | commit | used for |
|---|---|---|
| `qwen_4_push/AGENTS_2026_12_11/BRIEF.md` | `393f0a9049` | house style, commit discipline, words, deliverable list |
| `qwen_4_push/AGENTS_2026_12_12/WAVE5_STATUS.md` | `1cb2bfbdca` | the wave-5 lane results drawn on (INNER_MATCH, CARRIER_NONHELD, FORMATION_CONT, FORMATION_ENERGY, G0B_SURFACE, G0B_PHASE, FORMATION_NORM) |

## The record's own documents and data

| file | commit | used for |
|---|---|---|
| `astra_63_push/ONE_SHOT.md` | `74fbabafbb` | the six W1 CENTRAL rows with a compensating debit; the supply/charge-accounting sentence; the fitted table |
| `astra_63_push/LENSING.md` | `f700a12b4a` | section 3: `F = 0.56178`, `A = 0.43822`, `m` ceiling `0.78004`, `86.67%`, `m >= 0.836789 / 0.787286`; section 2's `m = 0.90` rows |
| `astra_63_push/README.md` | `736004a2ef` | work order item 1: the delivery `4 pi R^2 (N R' - J_r) + S`, the rule-6 amount, donor debit, nonnegative density, energy balance, no second phantom, all c/m/p variants |
| `astra_63_push/CLOSURE.md` | `6d19b7f2a9` | step 3 (G0b, count the phantom once, match every gain to a donor debit and energy balance) |
| `astra_63_push/THEORY.md` | `fbb4b0d5be` | the local system `F[C,Q]`, `W(p)`, shell equation, the phantom-once convention, moving-boundary work terms |
| `astra_63_push/compensated.json` | `74fbabafbb` | the compensated table `tenths_of_XMb`, `shell_edges`, `log10_Mb_edges` |
| `astra_63_push/compensated_results.json` | `74fbabafbb` | the six static records (read for context) |
| `astra_63_push/shells.json` | `24b957ae51` | the fixed shape family (`shells`, sums 0.8) |
| `astra_63_push/variants.json` | `f700a12b4a` | the frozen `chi2` polynomials and the `m = 0.9/1.0` shape scores; `log_cuts` |
| `astra_63_push/population.py`, `astra_63_push/response.py` | `74fbabafbb` | the record's projection machinery, run UNCHANGED into a scratch directory outside the repository |
| `closure_2026_11_29/RGK1_kids_stack_rows_adopted_rule/rgk1_layout_eval.py` (+ `rgk1_layout.npz`) | `2b49fa87e9` | `M3`, `Mph`, `node_params`, `R3_kpc` (the record's static layout and its settle radius) |

## Wave-4 / wave-5 read-only lanes

| file | commit | used for |
|---|---|---|
| `qwen_4_push/AGENTS_2026_12_11/QW4_G0B_FLUX/REPORT.md` | `cadf1c7f78` | `D_3 = 0.08570 / 0.07770`, `C_law/M_b = 8.9683 / 9.8998`, the corrected-sign identity, `Q_req` |
| `qwen_4_push/AGENTS_2026_12_12/QW5_INNER_MATCH/REPORT.md` + `QW5_INNER_MATCH_results.json` | `183b5fcafa` (report), `0ee9ada7cc` (results) | the full carrier member: cells `c`, `u_m`, `eta`, `X`, `rM`, `C_don`, `rho_0`, `rho_min_x`; the C5 full-support carrier minima `-5.602515e-05 / -4.217348e-05` |
| `qwen_4_push/AGENTS_2026_12_12/QW5_CARRIER_NONHELD/REPORT.md` | `9db154b619` | the annulus member and its `|p| <= 0.079432` normalisation (context for the member) |
| `qwen_4_push/AGENTS_2026_12_12/QW5_FORMATION_CONT/REPORT.md` | `f63dc6b0f7` | multi-stream continuation exists, the energy drift `1.512e-03` (M2), the signed-delivery ledger 240 out / 0 in, `tau*` convention |
| `qwen_4_push/AGENTS_2026_12_12/QW5_FORMATION_ENERGY/REPORT.md` | `90d3ec0b8a` | the continuation's regularized merge and its R3 drift FAIL (context for C3(d)) |
| `qwen_4_push/AGENTS_2026_12_12/QW5_FORMATION_NORM/REPORT.md` | `2bda0187b7` | the transport identity (delivered = brought), `A5 = 5.41/(C_law/M_b) = 0.603236 / 0.546476 < 1` |
| `qwen_4_push/AGENTS_2026_12_12/QW5_G0B_SURFACE/REPORT.md` + `QW5_G0B_SURFACE_results.json` | `7c7dc42cc4` (`bench`, `phase`, `P6_rows`, `P9_rows`) | `R_fold`, `C_law(R_fold)`, `D_fold`, `Rf_min/Rf_max`, `Q_req(fold)`, `P_patch`, `Phi_3/c^2` |
| `qwen_4_push/AGENTS_2026_12_12/QW5_G0B_PHASE/REPORT.md` + `QW5_G0B_PHASE_results.json` | `1962338638` | `D_bar = 0.025495 / 0.023443`, the phase maximum, `n_D_ge_1` |
| `qwen_4_push/AGENTS_2026_12_12/QW5_G0B_POST/REPORT.md` | `457d703426` | `Q_req = 2.00e11 / 2.52e11 M_sun` against `P_patch = 3.35e12`, the ledger's own numbers |
| `qwen_4_push/AGENTS_2026_12_12/QW5_CERT_MOTION/REPORT.md` | `73e6cb7388` | the member's certified slice `V = 0`, `j = 0`, `Q_tau = 0`, `J_0 = 0` |

## This lane's committed outputs

`FROZEN_CRITERIA.md` (`8eea034487`, alone first), `REPORT.md`, `DEPARTURES.md`,
`SOURCES.md`, `scripts/qw5gw_common.py`, `scripts/qw5gw_score.py`,
`scripts/qw5gw_member.py`, `scripts/qw5gw_flux.py`, `scripts/qw5gw_twins.py`,
`scripts/qw5gw_assemble.py`, `QW5GW_SCORE.out`, `QW5GW_MEMBER.out`, `QW5GW_FLUX.out`,
`QW5GW_TWINS.out`, `QW5GW_ASSEMBLE.out`, `QW5GW_SCORE.json`, `QW5GW_MEMBER.json`,
`QW5GW_FLUX.json`, `QW5GW_TWINS.json`, `QW5_G11A_WITNESS_results.json`, `twins/T1..T5`,
`twins/controls/C1..C4`. `_scratch/` is not committed.

## Reproduction

```
cd qwen_4_push/AGENTS_2026_12_12/QW5_G11A_WITNESS
python3 -B scripts/qw5gw_score.py /tmp/qw5gw_score   # needs numpy, scipy; rebuilds the machinery
python3 -B scripts/qw5gw_member.py
python3 -B scripts/qw5gw_flux.py
python3 -B scripts/qw5gw_twins.py
python3 -B scripts/qw5gw_assemble.py
```

The score script writes its scratch (`pop.npz`, `responses.npz`) OUTSIDE the repository in
the directory given as its argument (default `<system temp>/qw5gw_score`); nothing under
`astra_63_push/` is modified. Environment: python 3.13.9, numpy 1.26.4, scipy 1.14.1.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
