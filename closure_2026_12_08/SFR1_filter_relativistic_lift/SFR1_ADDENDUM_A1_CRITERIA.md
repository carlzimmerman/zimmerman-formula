# SFR1 addendum A1 (stated after the criteria froze, before any A1 number; not blind)

2026-12-08. The frozen file `SFR1_CRITERIA.md` (origin 459b57dfed) is not edited.

SFA1 addendum A1 (origin a2a5616b43, relayed by the coordinating session) reports the Gaussian member meeting every
line on both footings at one length, ell = 6.978 kAU (0.0338 pc), at the edge on both.

**A1 adds one health point:** GA at ell = 6.978 kAU on BOTH footings (canonical and alt, never pooled), run through the
same B1 and B2 rows, controls (KI(b), KC, KN, KL, B2 sign at N 96 and 128) and word logic as the frozen criteria, with
the same script (`sfr1_modes.py --a1`, outputs `sfr1_A1.json`, `sfr1_modes_A1.out`). G4, G5 do not depend on ell;
G9 is re-read at this ell. The A1 word is printed beside the frozen words, per footing; it does not replace them.

By-hand expectation: as the frozen section 6 (no ghost; B2 rho~ < 0 in the equatorial band, so UNSTABLE).

kappa = 1/2, 5.41 and ell FITTED. Adopts nothing. Changes no gate word.

## A1 extension (stated before any A1 number)

At the coordinating session's request, GA is also run at each footing's own interior length: canonical 6.732 kAU,
alt 7.105 kAU (`sfr1_modes.py --a1b`, outputs `sfr1_A1b.json`, `sfr1_modes_A1b.out`), same rows, controls and word
logic, printed beside. Same by-hand expectation.
