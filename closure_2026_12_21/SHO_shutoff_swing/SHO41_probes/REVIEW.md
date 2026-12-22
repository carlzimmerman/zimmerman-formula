# Review of SHO41's RESULT.md before publication (2026-12-22)

Checked against the stored outputs; no fit was rerun. "Errors" = galaxies and models in square unless noted. The frozen words, all tags and the claim about published distances are right (0.67 against 2 x 0.386; 1 is 4.3 errors away). Numbers not listed agree.

## Must change
1. **The rejection of the round relation is not said.** Page: "0 lies inside the range, 1 does not". Source: the frozen fit puts 0 at 2.6 errors, hence NEITHER. Of the 40 rows for A, 27 put 0 more than two errors away. Section 2 gives only the count against A = 1 (38). Serious. Add: "The frozen fit also rejects the round relation, by 2.6 errors, and so do 27 of the 40 rows; 0 comes back inside only on alt a0, in the second fit, or when the star model is loosened or the sample cut."
2. **"1.7 to 1.9" (second fit) and "2.5 to 2.8" (first), section 2.** Recomputed: second fit 1.9 with published distances, 2.2 to 2.4 with distances moved to 67.4. No 1.7 found. First fit 2.6 as frozen, but 2.0 (noise over one length) to 3.5 (ripple factor held) in `s41_choices.out`, and 2.4 to 2.9 with four groups. Write "2.0 to 3.5 in the first fit and 1.9 to 2.4 in the second". SWING_SUMMARY's "1.7 to 5" becomes "1.9 to 5".
3. **"100" for the first fit, four groups, section 3.** It stands in no output; `s41_choices.out` prints no gain for crossed splits. RESULT.md is older than both after-run outputs. Print it or remove it. Four groups cost 21 and 18 more numbers, not 7 and 6 as the column head says.
4. **"A lies between about -1.0 and +0.3", "B runs from -0.7 to +1.0".** These are central values of chosen versions, not ranges with errors. Other rows give A -2.20 and +0.43, B -1.70 and +1.96. Write "the central values of the main versions run from ... to ...".

## Should change
5. **FRAGILE is not explained, and the footings differ.** A's word changes on alt a0 (LIKE THE ROUND RELATION; canonical stays NEITHER) and with measured gas only; B's with measured gas only (NOT DECIDED). Say so.
6. **"Both fits show that this is wrong ... far more than chance halves".** True for pull at 1.45 and for disc length. In the second fit pull at the median (12) and tilt (14) lie within its random halves (up to 17). Its other pull cuts give A -0.39 (0.75), -0.26 (1.0), +0.01 (2.2). Limit it to those two.
7. **Section 3 is headed "found after the run".** One part was in the rules, printed beside: an own gradient for weak-pull galaxies. It gives A -0.29 +- 0.31, B +0.26 +- 0.45, and gains 26 for one number. The cut at 1.45 was also frozen.
8. **Simulations: two consequences missing.** If the action's field were true with such stars, the fits would return -0.02 and +0.28; the -1.00 and -0.37 found are 4.7 and 3.1 spreads lower, which speaks against the action. If the settling rule were true, the frozen fit would return B = -0.49 (0.56), close to the -0.73 found. So DOES NOT REPEAT could appear even if the rule were true.
9. **H2 "is not contradicted".** The frozen A lies 2.4 errors below -0.09 (2.0 with the model error). Write "the first fit lies 2.4 errors lower, the second agrees".
10. **Errors mixed without saying.** SHO39 against SHO41 (4.0, 2.7, 1.3 to 1.8) uses galaxies' errors only. With 0.23 added: 3.6, 2.4, 1.2 to 1.6.

## Small
11. "Small groups (barred, strong pull)": strong pull has 235 galaxies. "Not typed as barred" is counted twice, so 39 different rows.
12. The settling rule "level or slightly ahead (+1 to +6)": crossed splits give -2.9 to +2.1.
13. "a0 from 0.8 to 1.2 with the distance scale alone" joins two fits. Within one: 0.71 to 0.99, or 0.91 to 1.20.
14. Section 7: with SPARC's star gradient these galaxies give A = -1.67, so that gradient alone does not push A up.
15. The second fit split length and tilt at the median, not at 3.5 kpc and 57 degrees. Its canonical / alt sizes carry no errors.

## Other files
16. DEPARTURES, After 3: "the three choices above" - only two stand above.
17. SHO39's sentence "neither confirmed nor excluded" hides the frozen word. Add "(word DOES NOT REPEAT, FRAGILE, NOT REPEATED)".
18. Private strings: none found.
