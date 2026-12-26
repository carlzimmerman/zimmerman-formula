# PLG1 departures and choices

**All of D1 to D8 were written before any real reading.** Only made-up skies, made-up speeds and the known answers of section 6 had been looked at. The first run of the checks failed twice; D1 and D2 say why.

- **D1. The straight line is fitted to the light of all six classes at once** (their chi-square curves added), not through six finished points. On made-up skies the frozen two-step way gave a0 back 0.036 dex too high (line allowed: 0.03): a class whose light scatters high also claims a smaller error, so it pulls the line up. In one step: -0.014 dex. Still two numbers, both from light.
- **D2. Check (c) uses LSP1's own convention.** LSP1 took the concentration of UniverseMachine's halos from a curve that fades beyond its edge (Baltz et al. 2009) and then used the sharp-edged formula. With that, its +0.059 and +0.032 come back to the third decimal. With the plain NFW curve that the frozen page asks for, UniverseMachine turns the discs +0.073 and +0.048 dex too fast. The reading uses the plain curve, as frozen.
- **D3. Which word wins.** If L1 passes, one other line passes and two fail, two words of the frozen page apply. The harsher one counts: DOES NOT COME OUT.
- **D4. Part B leaves out discs below the tables' lower end:** log star mass below 9.26 on DESI's scale. The spin's a0 is read on the same discs. Part A keeps all 5,611, as frozen; for those below 9.6 the straight line is carried on.
- **D5. "Spread" in L4** is the root mean square in log pull, all points alike; points with a speed error below a tenth and an ordinary pull above zero. The forecast there is the middle (in log pull) of bare and squeezed.
- **D6. "Spread" in B1** is half the range that holds the middle 68 per cent of the discs, one simulated galaxy drawn for each disc from the 100 nearest in star mass. The middle dark mass is the median of those 100.
- **D7. The gas slope in L3** is GSH1's: radio discs, log ordinary mass 9 to 11.5, an own level for each quarter step, one common slope with mass inside the steps, robust.
- **D8. Halo masses in part B2** are compared in the light's own definition: 200 times today's critical density (136 solar masses per cubic kpc), the galaxy's own stars taken off. The halo keeps its concentration when its mass is changed.

**D9 was found after the reading, on 25 December, late.** It changes no word.

- **D9. SPARC's star masses on DESI's scale.** The frozen page takes 0.284 dex off all of them. That is the middle step between the two scales over all radio discs, most of them small. In the wide samples, disc by disc, the step falls from +0.5 dex at an own star mass of 10^9 to about 0 at 10^11. So SPARC's galaxies had been placed too low, by about 0.17 dex in star mass in the middle; for the largest by 0.27 (second program, a running middle) to 0.4 (first program, a straight line). Of the lines only L4 uses it, and it passes with either. The rows on SPARC written after the reading are given with the right step; what they said before is told beside them. Found while asking why SPARC and the wide samples want a different a0. The second writer was then asked, without being told any outcome, whether one constant is right, and found the same.
- **One stored output was behind.** `plg1_after_gap.out/.json` (frozen light), as committed first, still had the step of 0.284 in its rows for halos of light. It was run again with the right step and replaced. The page never quoted those rows; it quotes `plg1_after_gap_both.out`, which came back byte for byte.

Information only; adopts nothing; kappa = 1/2, 5.41 and L\* FITTED; footings never pooled.
