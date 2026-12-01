# SMF1 result (2026-12-01, Gaia DR3 only; says nothing about DR4)

Criteria 3181e05a15, no amendments. kappa = 1/2 FITTED; footings never pooled; not theory closed. Nothing here says the
data favour the framework.

## Word, as frozen: **SMF1 NOT READY: twin 1 does not bite**

- K1-K5: **9 of 9 pass** (`test_smf1.out`). From `sb1_dr3.json` (sha256 d93125f1...): 39 bins kept, R 6.25-26.91 kpc,
  1 dropped (30.86 kpc); sigma_stat recomputed independently to 1e-12; MWB1's `score_analysis` (sha256 pinned) and
  LFL1's `score` run on both footings; `mwb1_score.py --score` refuses the DR3 file.
- Twin 2 (3 % beyond 22 kpc): **bites** (K2 fails, exit 1).
- Twin 1 (bins kept to 30 kpc): **does not bite** (exit 0). SB1's DR3 curve has no bin between 27.5 and 30 kpc (the next
  is at 30.86), so the twin changes nothing on this input. The twin was badly chosen, not the builder: stated plainly,
  the frozen word is NOT READY and stays so.

## Post hoc, information only (DEPARTURES.md D1)
Twin 3 (bins kept to 35 kpc), added after twin 1 failed to bite: K1 and K2 fail (40 bins instead of 39), exit 1
(`test_smf1_MUTATE3_info.out`). It shows K1 catches a bin beyond 27.5 kpc; it does not change the frozen word.

## DR3 labels printed by K3 / K4 (NON-SCORING; the DR3 numbers were known before this lane)
MWB1, both footings: every P2 row NOT DIAGNOSTIC. LFL1, both footings: vector LEVEL. Said as MWB1's own rehearsal of
Ou+24's published curve says it: under this error model the DR3 curve separates form B from neither rival.

## On release day
After `sb1_curve_a2.py --run dr4` writes `sb1_dr4.json` in the SB1 folder:
`python3 -B closure_2026_12_01/SMF1_sb1_mwb1_measurement_file/smf1_build.py --run dr4 --input closure_2026_11_25/SB1_self_built_dr4_curve/sb1_dr4.json --out-dir <OUT>`
then `mwb1_score.py --score <OUT>/sb1_dr4_mwb1.json` and `lfl1_score.py --score <OUT>/sb1_dr4_mwb1.json`; the
random-only variant in separate calls, no weight.
