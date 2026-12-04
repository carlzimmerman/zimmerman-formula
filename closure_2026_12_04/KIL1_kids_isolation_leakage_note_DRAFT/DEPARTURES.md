# KIL1 departures from FROZEN_CRITERIA.md (committed alone first; append-only)

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.

- D1 (Lean, the hosted fraction). The criteria list "the 81 % and 78 % fractions within rounding". The note prints the
  hosted fraction as 77.6 % (one decimal, from 1 - 40,667 / 181,477), not KSY1 RESULT's "78 %", so the theorem checks
  77.6 within 0.05. The vetoed fraction is checked at both printings (81 and 81.4).
- D2 (an added source value). The framework section gives the two footings' a0 values (9.3603e-11 / 1.1312e-10 m s^-2),
  read from `closure_2026_11_19/LTP1_late_type_lensing_prediction/PREDICTION.md`. The criteria named that file for the
  host-free definition only. Also read and not listed by name in section 3: KSI2's FROZEN_CRITERIA.md (the 20,000-lens
  half floor and the 3-sigma null line), KSI1's and KSY1's DEPARTURES.md (the K2 figures 2.15 % and 0.80 %, the 25,210
  cells, the W10 profile's 4-sigma floor at 0.5-1.1 Mpc), ISO1's parent count and accuracy statement (80 %). Each is read
  by `KIL1_sources.py` and hashed like every other source.
- D3 (publish gate, stricter than FBL1's). FBL1's refusal logic accepts any committed file that names the note and
  Zenodo; this kit's own FROZEN_CRITERIA.md names KIL1 and Zenodo, so it would have passed. `KIL1_publish.py` also
  requires the file name to be a dated owner decision (`OWNER_DECISION_YYYY-MM-DD...md`). The refusal test has three
  cases beyond FBL1's six-case pattern (8 in all; the "does not name" case uses FBL1's own committed decision file).
- D4 (Lean, more theorems than listed). Besides the statements the criteria list, the certificate checks that M passes
  and W10 fails at 0.5-1.1 Mpc, that the HF gate fails (p < 0.01 with 0.5-1.1 and 1.3-2.7 Mpc passing, additive form),
  that HF's canonical 0.08-0.13 Mpc group fails and the alt one does not, and that every KSI2 half fails at
  0.5-1.1 Mpc. Each is a statement the note makes. 40 theorems in all.
- D5 (audit A6 detail). "Every decimal in the PDF text is a printed value or appears in a source file" is implemented
  as: in the set of printed needles, or a substring of one, or present anywhere in the 20 hashed source files. Typed
  definitional labels (radius groups such as 0.5-1.1 Mpc, 0.3 Mpc, 5.41) pass through the last clause.
- D6 (no independent review by this lane). As the request directs, this lane arranged no review; the coordinating
  session will have the kit reviewed. The builder's own read found and fixed, before the kit commit: wide tables, a
  ligature that hid a commit hash from the PDF text (commits now set in typewriter type), and footing-dependent numbers
  first printed for the canonical footing only (both footings now printed everywhere).
