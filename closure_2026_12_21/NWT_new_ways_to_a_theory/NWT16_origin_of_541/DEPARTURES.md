# NWT16 DEPARTURES from CANDIDATES.md (5ec2b7b0d5)

None changes a word, a line or the list of forms.

- **D1, post hoc number.** The script also prints the largest start whose stiff energy stays below 0.067 of the radiation at 1 MeV (0.386 times
  the baryons at mu_K 8.887e6). It was not in the candidates file. It is reported beside, and no word uses it.
- **D2, starts of 1e3 times the baryons.** At the sphaleron epoch the clock's stiff energy would then exceed the radiation by many decades. The
  drag turns it into heat in the plasma. ~~The ratio to the baryons is not affected, since baryon number is conserved~~ (wrong, see D9), but the baryon-to-photon ratio
  before the drag would have to be larger than today's. The entropy made was not computed. A start of zero or a small one avoids it.
- **D3, drag rate.** It is set as a constant number per e-fold (5) between the sphaleron freeze and z 1e12, not derived from a microscopic rate.
- **D4, the "tuned" test (P7).** The rule counts numbers that move the amount. The drag and the ramp also need dates inside wide windows. They
  are new functions of temperature in the action. The word "one input" means one tuned number, not one new ingredient.
- **D5, stiffness.** P1 to P6 pass at mu_K 8.887e6. With P4's line the ramp has a window only for mu_K >= 1.17e5 per Mpc; at the record's lower
  line 2.512e4 there is none. P4 is a cautious bound: for a slow, reversible ramp the plasma's entropy is the same before and after (hand argument,
  not computed).
- **D6, Lean.** The first compile of NWT16.lean failed on three proof steps in two theorems; the statements were not changed.
- **D7, output wording.** One line of nwt16.out says T3 is computed "after the forms"; it is a heading only.

## Added after the blind review (`../NWT16R_blind_review/REVIEW.md`, d128a5199d)

All nine corrections are accepted; none is disputed. The word stands, now marked "uniform universe only". `nwt16.py`, its outputs and the Lean files
are unchanged and were not rerun; where a printed number is superseded, it is listed here.

- **D8, not disclosed before: hot matter.** The switch was never tested in matter that is hot today. It flips back there (correction 1). RESULT's
  sentence that the coupling "ends, or becomes a total derivative, afterwards" was false for such matter and has been replaced.
- **D9, error in D2.** For starts of 1000 times the baryons at 131.7 GeV, the heat would raise the temperature to about 2e6 GeV, where sphalerons act
  and baryon number is not conserved. The struck clause in D2 is wrong for them, and the script's fixed background does not hold (correction 3).
- **D10, not disclosed before: instability.** The friction phase has negative charge and a negative squared sound speed. P1 to P6 test the uniform
  universe only (correction 4).
- **D11, friction presented as needed.** It is not, for the late-on variant (correction 2).
- **D12, P4 window coded loosely.** The script put the centre of the change at z 2e6; the frozen line asks for the change to be done by then. The
  printed "2.00e+06" and "1.17e+05" become 3.2e6 and 1.8e5 (correction 5).
- **D13, P7 range.** The friction's end was varied from z 1e11 to 1e13 only, not over its whole allowed window. It and mu_K count as tuned below z
  1.05e8 (correction 5). The graded setting is z 1e12.
- **D14, not disclosed before: the galaxy limit** mu_K <= 79 per Mpc, and that the smallest stiffness rests on P4 alone (correction 6).
- **D15, counting.** 10 forms could hit, not 11, and six use mu_K. With R541D's 79 energies the chance range is 2.5 to 37 % (correction 7).
- **D16, wording.** "Photon number" as a conserved tie should read entropy (correction 8). P5's line is too weak for small-scale structure (correction
  9). CANDIDATES.md is frozen and keeps the old text.
