# RGT2 addendum A1 frozen criteria: each footing at its own interior length (information only)

2026-12-08. Committed alone, before A1's script or any number of it. Written after RGT2's result (6ccb88ffcd) and
with SFA1 A1's rows at these lengths already read (`sfa1_a1.json`): not blind, post hoc. Whether one ell must serve
both footings is Carl's decision, so both readings are printed. Adopts nothing; changes no gate word; RGT2's graded
tally (shared ell 6.978 kAU) stands as graded.

- **Lengths:** canonical ell = 10^(106/128) = 6.732 kAU, alt ell = 10^(109/128) = 7.105 kAU, each footing at its
  own length. RGT2's shared 6.978 kAU row is printed beside both.
- **Rows and lines:** as RGT2_CRITERIA.md section 2. G1, G2 and G3 come from this addendum's re-run at each footing's
  length. G6, G10a and G16 come from the same bounds with this ell (R5 2 (ell/R)^2 at R = 80 pc; width sqrt(2) ell).
  Every other row is as RGT2. Qualifiers AT THE EDGE (SFA1 A1's edge test), POST HOC and ONE DRAW are printed beside.
- **Control C_SFA1_A1:** the re-run reproduces `sfa1_a1.json`'s row at each length to 1e-9 relative (chi2, Q2,
  planets), with S4_each and EXT_each identical. Fail -> that footing's rows NOT EVALUABLE. KR as RGT2.
- **Lean:** `RGT2_A1.lean` exit 0 (words and tallies), `RGT2_A1_MUTATE.lean` exit 1.
- **By hand:** both footings at their interior lengths: G1, G2, G3 PASSES (canonical 6.732 is not AT THE EDGE; alt
  7.105 is AT THE EDGE), G6 FAILS. Tally the same as RGT2's: 6 / 5 / 2 / 4 on each footing.

kappa = 1/2, 5.41 and ell FITTED. Information only.
