# Carl's decision 2026-12-09c: SEF2's cross-term floor member, window narrowed to lambda_s >= 3.16e-5

Carl's words, in reply to the question "Do you want me to write that narrowing (lambda_s >= 3.16e-5) into a
Carl's-decision file?": **"Yes, write it"**.

## What is decided

SEF2's static-exact floor member, q = 2u A . D chi with kappa = 2u - u^2, is carried forward only on a narrowed window.
SEF2 published it (origin 32a198d3c5) with a joint window of 660 cells per footing.

**Narrowed window (both footings, the same cells):**
- **lambda_s:** {3.16e-5, 5.62e-5, 1e-4, 1.78e-4}, the SEF2 grid rows >= 3.16e-5.
- **kappa:** 1e-12 to 3.16e-7. This is SEF2's own kappa range on those rows.
- **Count:** 92 of 660 cells per footing.

## Why (the record)

- **MSP1** (origin 60b3d8aaf3): moving-Sun planet lines MET IN PART. Canonical 637 of 660, alt 590 of 660. All 92
  cells above pass.
- **MSB1** (origin 9e38abb8ed): the boost for moving systems is KEPT IN PART, and exactly these 92 cells pass on both
  footings. The rows are:
  - wide binaries at 370 km/s, 5 to 30 kAU;
  - galaxies at 600 km/s, 1 to 30 kpc;
  - |B - 1| <= 0.10.

  Below lambda_s = 3.16e-5 two things fail:
  - binaries lose the boost (lambda_s ≲ 1e-6);
  - galaxies' inner kpc swing (1.8e-6 to 1.8e-5), from V's zero crossing and the resonance.

## Bounds on the decision

- **It narrows a candidate's window.** It does not adopt the member into the theory. Form B and the law stay as
  recorded. **No gate word changes**: G2, G8, G16 and every other G row are unchanged, and the tally is unchanged.
- **The window rests on frozen-Fourier linear estimates.** MSP1 and MSB1 state this in their limits: no nonlinear
  field solve, c constant over the band, single speeds, and orientation-averaged boosts. A later field solve may
  revise it.
- **The ±0.10 boost lines are MSB1's, not data fits.**
- **The 92 cells inherit SEF2's open items:**
  - which G sets a0;
  - the clock-matter coupling (~u 4 pi G rho);
  - MSP1's mutant did not certify the grading in suppressed cells. That does not touch these 92 cells, where M is
    within 0.004 of 1 (MSP1: 1.0032 / 1.0037 at 3.16e-5).
- **Pulsar alpha_2 and Cherenkov counts restricted to the 92 cells are not recomputed here.** They are open.

Information for future lanes: any lane on this member uses the 92-cell window unless Carl says otherwise. kappa = 1/2,
5.41 and ell FITTED.
