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
