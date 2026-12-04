# KHS1 departures from FROZEN_CRITERIA.md (f40f550009; origin 76ebad05d8)

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.

- D1 (an added check, stricter than section 4). The audit has a tenth check, A10: every decimal number printed in the PDF
  text appears in one of the cited source files (as printed, or with trailing zeros dropped). Twin T-i plants a decimal
  found in no source; it bites. Twins T-i and T-j (the open premise's name dropped from page one) are added to the eight
  the criteria implied.
- D2 (scope, stated so the owner sees it). KAV1 section 4 (a0 is a constant of the action, so the action cannot make a0
  follow an evolving rho_DE(z)) is the same question as AZT1, whose rewording / erratum is a pending owner decision. The
  note leaves both out and says only that a0's evolution with redshift is outside its scope.
- D3 (related records). PAS (10.5281/zenodo.24752747) is entered as isSupplementTo and the kappa-branch closure note v1.2
  (10.5281/zenodo.24721031) as references; both DOIs are read from their deposit records. PAPER72 v1.8 and CLS1 are not
  entered: neither is about kappa's status. Creators, licence and record form follow FBL1.zenodo.json (itself from
  DR4XA1's).
- D4 (wording). The kappa-branch closure note's word is quoted from its deposit record (DEPOSIT_RECORD.md), not from the
  note's PDF, and the text says so. The 1/2-to-measurement sigma distances (+0.87 / +1.99) are quoted from the PAS note's
  TeX, where the measurements are the CFG493 values KFP1 also quotes; the Lean certificate checks they follow from those
  values within rounding. The values the campaign rules say not to quote (0.551, 0.465) are not printed.

- D5 (the independent review, done). An independent Opus review read the PDF against the lane files without this kit's
  conclusions. It found every number and lane word faithful to the sources, and 16 findings, all applied (the
  coordinator checked the two must-fix items against KVR1 RESULT lines 69-71 and KAV1 RESULT lines 38-41). Every new
  number or sentence is read by KHS1_sources.py from the lane files:
  1. KVR1's sensitivity caveat quoted verbatim (literal c H0 / 6 graded as determinate would read NEAR MISS at 0.583 /
     0.4824; graded MENU because the derivation is in de Sitter); "neither" became "none of the five menus".
  2. Page one no longer says "its two finite kernels": for the adopted interpolating function no finite vacuum exists;
     two alternative kernels give 0.984 and 3.545 (canonical).
  3. "Certified in Lean" narrowed to every algebraic step; the physical laws are inputs, not checked; 1 sr enters as the
     real number 1 (KappaHalf.lean: `SolidAngleLength 1`).
  4. "Each of the seven standard lengths KFP1 checks" replaces "every standard isotropic length".
  5. KME1's library: its own Lean comment ("a0 enters only through its definition and the Unruh temperature it names")
     is quoted, and the note says the certificate shows the library is silent on kappa, not that physics is.
  6. KME1's consistency rule quoted as "a judgement fixed in advance" with its sentence on the 337 mixed landings; the
     mixing example (a sphere's mass counted over a cone's angle) quoted; 342 labelled canonical footing.
  7. Status: KME1's second-footing row T7 is quoted verbatim (one premise cannot give 1/2 on both footings for one a0;
     kappa_alt = 0.4137). The review's paraphrase ("on the alt footing it does not describe the vacuum") was not used;
     KME1's own words were, with "Premise A is a statement about the vacuum density" before them.
  8. "FITTED" defined (chosen to match the data, not derived, not the best-fit value); a0 defined at first use.
  9. Terms: the footings glossed; khronon, J(0), RAR kernel and attractor marked as KAV1's terms. The review said
     "section 3"; in this note KAV1 is section 4, so the sentence says section 4.
  10. KVR1 item: 4 distinct values; 4 of the 5 duplicate register rows; R19 a new trial (counted from KVR1's
      look-elsewhere sentence).
  11. Status: KAV1's section 4 (a0 is a constant of the adopted action) is named and left to a separate record. This
      narrows D2: the note now mentions that section, and still says nothing on AZT1 or on a0(z) itself.
  12. "It repeats neither earlier note" replaced; the new parts named (T6e, the relativistic check 0.7454 c, the three
      searches).
  13. The T6e quote's full stop moved outside the quotation marks.
  14. The RAR value is said to duplicate K205 (no new trial).
  15. The closure note's word extended to "The theory is NOT closed."
  16. ASCII quotes marked "(quoted in the source's ASCII)".
  The Zenodo summary carries 2, 3, 4, 8 and the Verlinde sensitivity. PDF still 4 pages; audit, twins and refusal test
  rerun after the fixes.
