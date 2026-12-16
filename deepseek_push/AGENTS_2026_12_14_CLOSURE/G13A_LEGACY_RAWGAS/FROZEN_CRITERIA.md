# G13A_LEGACY_RAWGAS — FROZEN CRITERIA

Lane `deepseek_push/AGENTS_2026_12_14_CLOSURE/G13A_LEGACY_RAWGAS`, deepseek_push wave 2026-12-14.
Committed ALONE, before any script, cache file or number exists in this folder. Information
only: adopts nothing, changes no gate word. kappa = 1/2, 5.41 and L* FITTED; footings never
pooled. Not blind: the author knows KLC1 (Legacy shear: Z +3.6632/+3.3788 with the record gas),
RAW13b (raw eRASS1 gas, AtomDB APEC: F = [1.406047524129914, 1.2941958414499861,
1.241652307592411], s = 2.825; Z +2.0693/+1.8520 on KiDS-1000), and ZN4's line |Z| <= 2.

## Question

G13a = ZN4's G-OUT-M3: Z = (meas - pred)/s on the outer shear band of the heaviest
catalogue-MGAS500 tercile (109 clusters). Two record corrections each move G-OUT-M3 toward the
line: the KiDS-Legacy shear stack (KLC1) and the raw eRASS1 gas normalisation (RAW13b, APEC).
**Does the combination of the two — never computed — put G-OUT-M3 under the line on both
footings and both h cells?**

## Inputs (read-only, committed)

- Shear: KLC1's Legacy set `closure_2026_12_09/KLC1_kids_legacy_cluster_outer_shear_g13a/set_LEGACY`
  (x7_measure_percluster.npz, x7_analysis_results.json, x2_replay_percluster.npz).
- Gas: RAW13b's APEC PRIMARY F per catalogue tercile (M1, M2, M3) and outer slope s = 2.825
  (raw13b_apec_fit.json `sweep.central`), the values RAW13b graded as APEC_PRIMARY.
- Grader: ZN1's `zn1_grade.py` text with ZN4's substitutions and `zn4_shapes.json`, driven
  exactly as KLC1 drives it (worker under `klc1_shim.py` redirecting the shear-profile files to
  the Legacy set) and as RAW13b drives it (the gas template's `10 ** 0.111` replaced by the
  per-tercile F; `RAW13_SLOPE` = s). No file edited; patches in memory only.

## Gates

- **G-A (main).** Legacy shear + APEC PRIMARY F, s = 2.825, both f* cells (0.034, 0.0615), both
  footings, both h cells (0.672, 0.686). Word: `LEGACY-RAWGAS PASS` if |Z| <= 2 in both h cells
  at f* 0.034 **and** at f* 0.0615 on both footings; else `LEGACY-RAWGAS FAILS`.
- **G-B (slope variant).** Legacy + APEC V1 (s = 2.7774, F = [1.3931568029453032,
  1.3001695780332903, 1.241652307592411]); same gate.
- **G-C (calibration variant).** Legacy + APEC V3 (X-COP-calibrated, F = [1.355189412351036,
  1.247383514242943, 1.1967405313072434], s = 2.825); same gate.
- **G-D (fragility).** The five APEC sweep items that crossed on KiDS-1000, each as its own job
  on Legacy, same gate: abund 0.5, ARF x1.1, N_H 1e20, clump 1.5, s + 1 sigma. A main PASS that
  any of these flips is reported `FRAGILE`; the word does not change.

## Controls (must hold before any word)

- **K0.** Legacy + record gas (F = 1.0115794542598986 all, s = 2.7774425603108597) reproduces
  KLC1's LEGACY cells: G-OUT-M3 Z +3.6632 (h 0.672) / +3.3788 (h 0.686), f* 0.034, to 1e-3.
- **K0b.** KiDS-1000 shear (no redirect) + APEC PRIMARY F reproduces RAW13b APEC_PRIMARY:
  Z +2.0693 / +1.8520, f* 0.034, to 1e-3.
- **MUTATE.** Legacy + record gas must NOT equal the main cells (the gas substitution is
  load-bearing); if it equals, the run is VOID.

## Word scale

The lane is information only. It reports the four cells per job and a plain reading under
ZN4's frozen line; it changes no gate word (a word moves only by a decision Carl dates).

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled;
adopts nothing; changes no gate word.
