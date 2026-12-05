# DR4TIA1 departures (append-only; each entry committed alone before it is used)

POST HOC, information only. The registered Gaia DR4 wide-binary label stays UNDECIDED on both footings whatever this lane
reads. kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.

## D1 (2026-12-05, after the known-answer commit 421dc56ce4, before the calibration and any blind sky)

Seen so far: the known answer (KA, committed), and ONE smoke-test sky of the central population drawn while timing the code
(seed 998, not a criteria seed; never fitted, no gamma-hat or median seen): its first-draw flow (7,416 -> plx consistency
6,801 -> sep 6,792 -> RUWE 6,460 -> ipd 5,815 -> RV 5,803 -> NSS 5,319 -> triple 4,703 -> vtilde error 4,549), first-draw
companion-veto share 0.308, 3,645 pairs holding a companion before selection, 7,413 pairs after conditioning. These
numbers are of the same kind as the veto check of section 4, so the reader should know they were seen; nothing was changed
because of them.

1. Commit order: the companion terms live in `tia1_lib.py`, which was committed with the known answer (it is the same module
   the P-0 skies use). No companion sky was produced by that commit's code run. The injection-stage commit adds the
   calibration (`tia1_calib.py`), the blind runner (`tia1_blind.py`) and sf_DR4.
2. The pipeline copy (`pipeline_copy/*.py`) is kept out of git: the registered `wide_binary_pipeline.py` carries a machine
   path in an unused DR3 dry-run constant, and the lane's rule forbids writing such a path. `make_pipeline_copy.sh` makes the
   copy; `tia1_lib.py` checks it against `pipeline_copy/SHA256.txt` at every import.
3. Calibration set (section 3): the pairs passing cuts 1-6 AND the mass range (the copy's `frozen_cuts` with every later cut
   neutralised; mass range removes 6 pairs at its own, later, stage in the registered flow), not exactly the 13,141 that
   reach cut 7. The frozen target stays 3,178 / 13,141; the set's own real RUWE rate is printed beside it.
4. TV is run on its first draw only (no conditioning and no fit): its pass rule reads only first-draw veto counts.

## D2 (2026-12-05, after the first calibration run, before any blind sky)

Seen: the first calibration output (non-velocity; `tia1_calib.py` as first written, uncommitted; its D2 edit is committed with the injection stage): G0c PASS (13,141 /
9,963); the calibration set's own real rate of pairs with a star at RUWE >= 1.4 is 0.0840, not the frozen target 0.2418,
because **2,071 of the 13,131 pairs (15.8 %) have a star with no DR4 RUWE (NaN)**; `ruwe < 1.4` is false for NaN, so the
registered cut 7 removes them, and 2,071 of its 3,174 removals in this set are missing values, not detections (the record's
V-RUWE fallback variant concerns the same nulls). The model's RUWE rates at sf 0.5-4 (0.063-0.338) and the frozen rule's
sf_DR4 = 2.0101 were seen. No sky was drawn.

Change (before use):
1. P-DR4's target is the RUWE rate among calibration pairs whose two stars both HAVE a RUWE: 1,196 / 11,060 = 0.1081 (the
   model has no missing RUWE). sf_DR4 = linear interpolation of the same grid at that target (printed by the rerun).
2. The frozen-rule value sf 2.0101 is not run separately: T2 (sf 2.00, 24 skies) is that population to within 0.5 % in
   fraction, and its numbers are reported under both names.
3. Veto check: the real companion-veto share is recomputed the same way, the RUWE stage taken among finite-RUWE pairs:
   1 - (1 - 0.1081)(9,822 / 9,963)(9,543 / 9,816)(8,951 / 9,543)(8,932 / 8,951) = 0.200 (the frozen 0.320 is printed
   beside it). The [0.5, 2.0] ratio rule is unchanged and applied to 0.200.
4. Information, not a change: the model's ipd-stage rate (0.05-0.33) is far above DR4's 0.014 at every sf; DR4's own
   pipeline removes pairs whose star sits in two pairs (stage D) before cut 8, which takes most resolved and partly
   resolved companions out earlier; the model's ipd and triple rates are therefore not comparable with DR4's cut-8 and
   cut-13 counts, and the veto check reads the combined share only.

## D3 (2026-12-05, after the D2 calibration rerun, before any blind sky)

Arithmetic correction of D2's numbers, rule unchanged. D2 wrote 1,196 / 11,060 = 0.1081; 1,196 counted the 93 pairs that
hold one star without RUWE and one at RUWE >= 1.4. D2's rule as written ("pairs whose two stars both HAVE a RUWE") gives
1,103 / 11,060 = 0.0997 (`tia1_calib.out`), so sf_DR4 = 0.7923, and the veto check's real share is
1 - (1 - 0.0997)(9,822 / 9,963)(9,543 / 9,816)(8,951 / 9,543)(8,932 / 8,951) = 0.192. Seen: the rerun's output only.
