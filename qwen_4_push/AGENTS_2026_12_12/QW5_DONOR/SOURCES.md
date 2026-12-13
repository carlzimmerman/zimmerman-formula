# QW5_DONOR · SOURCES

Every record file read by this lane, with its commit pin (`git log -1 --format=%h` on the path
at the time of writing). Read-only everywhere; nothing outside this lane's folder was written.
All paths are relative to the repository root.

## Governing briefs

| file | commit | used for |
|---|---|---|
| `qwen_4_push/AGENTS_2026_12_12/WAVE5.md` | `6dfecff195` | the wave-5 dispatch, the termination line |
| `qwen_4_push/AGENTS_2026_12_12/WAVE5_STATUS.md` | `9bc6ee4169` | the wave-5 lane results drawn on (G11A_WITNESS, GATE_PATHS, INNER_MATCH, G0B_SURFACE, G0B_PHASE, FORMATION_NORM) |
| `qwen_4_push/AGENTS_2026_12_11/BRIEF.md` | `393f0a9049` | house style, commit discipline, words (`BRIEF.md` does not exist in the 12-12 folder; `WAVE5.md` is the dispatch record) |

## The record's own documents

| file | commit | used for |
|---|---|---|
| `astra_63_push/LENSING.md` | `f700a12b4a` | section 3: `F = 0.56178`, `A = 0.43822`, ceiling `0.78004`, `86.67%`, `m >= 0.836789 / 0.787286`; section 4 work order 1 (charge-weighted share, donors, `A/(0.90 F)`, "unless a demonstrated donor term changes the accounting") |
| `astra_63_push/ONE_SHOT.md` | `74fbabafbb` | the compensated table; `Supply.lean`'s prose: `(F,S) = (0.69277, 0.24125)` at `z = 0`, `(0.59972, 0.24838)` at `z = 0.3`, demand `75.3% / 59.6%`, peak local depletion `86.4% / 66.9%`, volume `91.4% / 93.1%`; "aggregate supply alone is insufficient" is `CLOSURE.md` |
| `astra_63_push/README.md` | `736004a2ef` | work order item 1: derive a shear-independent recipient population, identify donors, integrate `4 pi R^3^2 (N R' - J_r)`, the rule-6 amount, matching donor debit, nonnegative density, energy balance, no second phantom |
| `astra_63_push/CLOSURE.md` | `6d19b7f2a9` | step 4: "Assign donors spatially. Enforce total withdrawals from each volume element <= available charge across all overlapping hosts... The prior 91-93% summed volume is a warning about overlap. Aggregate supply alone is insufficient." |
| `astra_63_push/THEORY.md` | `fbb4b0d5be` | the local system `F[C,Q]` and the phantom-once convention (context) |
| `astra_63_push/Supply.lean` | `74fbabafbb` | the record's own supply theorem: `S*m <= 1-F`, `F + 41.875 S < 11.81`, `m(11.81 - F) < (1-F) 41.875`, under `F <= 0.7`, `S <= 0.25`, `m <= 1` |
| `astra_63_push/population.py` | `74fbabafbb` | the record's charge-weighted population accounting; run UNCHANGED into this lane's `_scratch/` |
| `astra_63_push/replay.py` | `24b957ae51` | the save-disabled exec used by `population.py` (no record file written) |
| `astra_63_push/compensated.json` | `74fbabafbb` | the four mass intervals (edges `10.0`, `10.477117573797676`, `10.846733971313824`, `11.06169800325293`, `11.3`), the rows `[0,0,0,5,5]`, `[2,2,2,0,4]`, `[0.5,0.5,3.5,2,3.5]`, `[0,1,1,2,4]` tenths of `X M_b` |
| `astra_63_push/variants.json` | `f700a12b4a` | the `c`-variant chi-square polynomials and the KRR1 line `73.68263852` (the `m_min` roots) |
| `astra_63_push/shells.json` | `24b957ae51` | the fixed-shape family (sums 0.8) - context only |

## The record's data and machinery

| file | commit | used for |
|---|---|---|
| `closure_2026_12_10/FDP1_field_depletion_cost/fdp1.py` | `b74fb17773` | the budget machinery (`budget_z`, `mf`, `Mph`, `MTA`, `RHO`) executed read-only through `population.py` |
| `closure_2026_12_10/FDP1_field_depletion_cost/fdp1.json` | `5090509fd7` | `z\|canonical` / `z\|alt` rows: `F`, `A`, `E`, `D`, `rho_f` at `z = 0` and `0.3`; `K0` audit: `f` range, `f = 1` crossings, `E` split |
| `closure_2026_12_10/FDP1_field_depletion_cost/RESULT.md` | `cc11a8aa1d` | the budget words (INFEASIBLE AT z = 0; feasible at z = 0.3), `TRANSFER FORBIDDEN`, the volume fractions |
| `closure_2026_12_10/FDP1_field_depletion_cost/FROZEN_CRITERIA.md` | `d8fe4b59a8` | FDP1's frozen protocol (read for provenance) |
| `closure_2026_12_10/FXG11_g11a_fix/fxg11_a2.json` | `d151e76608` | `budget\|canonical` / `budget\|alt`: `X = 59.486123673272104 / 59.50285020948403`, `xta1`, the bin-1 node `lgMb = 10.223445774193328` |
| `campaign_fresh_gravity/CFG556_halo_model_matter_power/cfg556_halo_model.py` | `038221231b` | the Tinker08 mass function and `Delta_ta = 11.81` (through `fdp1.py`, read-only) |
| `closure_2026_11_29/RGK1_kids_stack_rows_adopted_rule/rgk1_layout_eval.py` | `2b49fa87e9` | `node_params`, `M3` (the K3 stock), `Mph` |
| `closure_2026_11_29/RGK1_kids_stack_rows_adopted_rule/rgk1_layout.npz` | `2b49fa87e9` | the frozen node grid (`LMG`, `ZG`, `R3_kpc`, parameters) |

## Wave-5 read-only lane

| file | commit | used for |
|---|---|---|
| `qwen_4_push/AGENTS_2026_12_12/QW5_G11A_WITNESS/REPORT.md` | `dcc4d55139` | K1 (`0.505602` vs `A = 0.43822`, `1.1538x`, `m_min 0.836789` vs `0.78004`, `1.0728x`), K3 (`X M_b = 59.486124 / 59.502850` against stock `0.000000`), open step 3 (a donor with measured depletion; FDP1 overlap `91.4 / 93.1%`), `P_patch = 3.3459e12 M_sun` |
| `qwen_4_push/AGENTS_2026_12_12/QW5_G11A_WITNESS/FROZEN_CRITERIA.md` | `8eea034487` | the frozen C2 population reading (`F = 0.56178`), C3 donor ledger, the K1/K3 definitions |
| `qwen_4_push/AGENTS_2026_12_12/QW5_G11A_WITNESS/QW5_G11A_WITNESS_results.json` | `dcc4d55139` | the committed C1-C6 numbers used as cross-checks |

## This lane's own files

| file | commit | content |
|---|---|---|
| `FROZEN_CRITERIA.md` | `f7c244ed63` (alone, first) | the frozen question, enumeration, conditions, words, twins, controls |
| `scripts/qw5dn_common.py` | this lane | read-only loaders, the population run, ceilings, spatial model, RGK1 stock |
| `scripts/qw5dn_inventory.py` | this lane | the inventory, ledger, ceilings, invariant; writes `QW5_DONOR_results.json`, `QW5DN_INVENTORY.out` |
| `scripts/qw5dn_twins.py` | this lane | runs the five twins and six controls; writes `QW5DN_TWINS.json`, `QW5DN_TWINS.out` |
| `scripts/qw5dn_assemble.py` | this lane | the mechanical word; writes `QW5DN_ASSEMBLE.out` |
| `twins/T1..T5` | this lane | the five content twins (must fail) |
| `twins/controls/K1..K6` | this lane | the six controls (must pass) |
| `_scratch/` | untracked | `pop_z03.npz`, `pop.out` - `population.py`'s only write, never committed |

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
