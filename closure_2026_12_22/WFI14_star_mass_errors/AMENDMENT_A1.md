# WFI14 amendment A1: how the classes are formed, and how the check is planted

2026-12-22. Committed before any scatter between two real star masses was computed. No word, line or bracket changes.

**What went wrong.** Check (a) failed twice (`wfi14_masses_plant_first.out`, `_second.out`).
1. *Classes by the mean of all masses.* Galaxies whose DESI mass is far too high are pushed into the heavy class, so DESI's error reads too large there (0.172 for 0.138 planted).
2. *Planting.* The true mass was chosen to fit a given DESI mass. A survey is limited in light, not in DESI's error, so the error must come after the true mass.

**What changes.**
- DESI's error is read with classes set by **the other mass** (B, or C where B is missing); the errors of B and C with classes set by A. The error of the galaxies as picked by A is printed too: that is what the heavy class of the sky holds.
- Blue middle and heavy galaxies share one fit (few triples).
- Planted true masses are drawn so that true mass plus error has the real distribution of DESI's masses per colour. A class with fewer than 30 triples is not graded.

**Third run** (`wfi14_masses_plant.out`). As written in the criteria (rms 0.138, 3.4 per cent beyond 0.3 dex, shared 0.08): rms back within 0.004, tail 3.1 per cent, shared part 0.080 and 0.085: **PASS**. Two further plants: small error 0.05 with a large shared one of 0.15: PASS (0.011; 0.137 and 0.156). Large error 0.225: within 0.004 in every class but heavy red, which held 2 triples there (not graded by the rule above); shared part PASS.

Small slip to carry: B's error is read up to 0.016 too high.
