# RGT2 addendum A1 RESULT: each footing at its own interior length (information only)

**At its own interior length (canonical 6.732 kAU, alt 7.105 kAU), each footing tallies 6 PASSES (G1, G2, G3, G7,
G12, G14) / 5 FAILS (G0, G6, G10, G11, G13) / 2 NOT DECIDED (G15, G16) / 4 NOT GRADED FOR THIS COMPLETION (G4, G5,
G8, G9). That is the same as the shared 6.978 kAU reading (RGT2, 6ccb88ffcd). Read with SFR1's words (RESULT
babb31f6f7; criteria 459b57dfed; addenda 217e59b298, c04b473a54), it is 9 PASSES (adding G4, G5, G9) / 5 FAILS / 2 NOT
DECIDED / 1 NOT EVALUABLE (G8, UNSTABLE beside) on each footing, at either length.**

Criteria: `RGT2_A1_CRITERIA.md` (origin 249a0aa4c6), committed alone; post hoc, not blind. Whether one ell must serve
both footings is Carl's decision, so both readings are printed. Adopts nothing; changes no gate word. kappa = 1/2,
5.41 and ell FITTED.

| row | canonical, own 6.732 kAU | alt, own 7.105 kAU | shared 6.978 kAU (RGT2), can / alt |
|---|---|---|---|
| G1 Q2 / Park | 0.292 PASSES (0.169 x Hees) | 0.291 PASSES (0.168 x Hees) | 0.262 / 0.307 |
| G2 bins chi2 (line 14.07) | 12.03 | 13.19 | 12.40 / 13.11 |
| G2 pooled, 4 populations | 1.1706 (band 1.1614-1.1814) | 1.2231 (band 1.1917-1.2267) | 1.1631 / 1.2250 |
| G2 pooled, 16 populations | 1.1723 +- 0.0049 | 1.2011 +- 0.0053 | 1.1670 / 1.2028 |
| G2 word | **PASSES**, POST HOC (not AT THE EDGE) | **PASSES**, AT THE EDGE (chi2 > 13), POST HOC, ONE DRAW | PASSES, AT THE EDGE on both |
| G3 worst planet / line | 0.759 (Saturn) PASSES | 0.788 (Saturn) PASSES | 0.681 / 0.832 |
| G6 Pal 4 | FAILS (Delta >= 15.06), FRAGILE | FAILS (Delta >= 17.04), FRAGILE | FAILS / FAILS |
| G10a | PASSES (R5 at this ell, R = 80 pc: 3.3e-7) | PASSES (3.7e-7) | PASSES |
| G16 | NOT DECIDED (12-07n) | NOT DECIDED (12-07n) | same |

Relativistic rows, from SFR1 (as the coordinating session relayed it and as its RESULT reads):
- G4 (|c_T - 1| <= 1.3e-40), G5 (slip <= 9.9e-8) and G9 (alpha <= 7e-12) PASS by scaling on both footings.
- G8 is NOT EVALUABLE as frozen (controls KN and KL failed). Beside it: NO GHOST but UNSTABLE for every member on both
  footings, at every health point including 6.978, 6.732 and 7.105 kAU. The clock's unfiltered charge is negative in
  the external-field band beyond about 4 ell, and its growth is unbounded in k.
- G0a is not among SFR1's words. G0 FAILS on G0b either way.

The squeeze is unchanged at either length. The binaries pass only because the filter is about 0.05 pc wide, which
leaves Pal 4 unscreened (G6 FAILS).

Controls:
- **C_SFA1_A1 PASS:** the re-run reproduces `sfa1_a1.json` at 6.732 (canonical) and 7.105 kAU (alt), max relative
  difference 0, with S4_each and EXT_each identical.
- **KR PASS:** 2.99 GB.
- **Lean:** `RGT2_A1.lean` exit 0; `RGT2_A1_MUTATE.lean` exit 1.

Note: RGT2's G10a line quoted SFA1's R5 bound (7.35e-6, taken at SFA1's largest ell). The same formula at these
lengths gives about 3.5e-7. The word is the same.

Files: `rgt2_a1.py` (+ `.out` / `.json`), `rgt2_a1_grade.py` (+ `.out` / `.json`), `RGT2_A1.lean`,
`RGT2_A1_MUTATE.lean`, `*_lean.out`. Run logs are git-ignored.
