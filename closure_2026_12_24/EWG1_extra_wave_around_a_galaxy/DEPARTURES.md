# EWG1 departures and notes

The [page](FROZEN_CRITERIA.md) (27cac0bffa) was not touched. 2026-12-24.

- **D1, the edge.** The page says "a smooth edge". Calm charge at rest has no freedom there: wherever it is, the balance fixes its density. So its density stops at the edge in one step; pull, y and flux go on smoothly, and the push ends farther out, where the flux falls to the threshold.
- **D2, my hand formula was wrong for tiny lam and for lam = 0.** Section 6 has the density of all matter, rho, in the bracket. E1's patch gives the same, because I held it still by hand: flat space with matter in it is not at rest under its own gravity. The second worker found this and said so without knowing my formula. In a galaxy truly at rest the plain matter terms cancel exactly, and terms a million times smaller decide: P s0 of the push and rho_calm y. E2, which starts from a true rest, had to show it, and does. So:
  - at lam = 0.001 nothing changes: there lam k^2/(8 pi G) is 8e2 (100 kpc) to 8e6 (1 kpc) times rho;
  - E1's first rows for lam = 1e-9 and 0 ("rings, energy negative" at 10 and 100 kpc) were wrong and are taken out. [ewg1_all_lam.py](ewg1_all_lam.py) replaces them;
  - my expected word for lam = 0, NEGATIVE ENERGY (0.8), is wrong for the inner part of the galaxy.
- **D3, one sabotage was not seen as the page asks.** With N taken from the push's field alone the count stays 12: N also stands in front of the charge's m f y, and meets y there. With N taken from both, the count falls to 11, as without a push. That is the sabotage that counts now.
- **D4, E2's second order.** The part at rest is checked against computer algebra and against second differences of the exact action. The part with the shift is of second order from the start and is written by hand; the cancellation of D2 is used there in its exact form.
- **D5, lines set by me.** The page gives none for "the first-order change vanishes". First run: 4e-5 of its terms, against a line of 1e-5. For one trial I set 1e-4. The cause was the size of the step; with that taken off it is 1e-8, and the line is 1e-5 again.
- **D6, the grid.** The first grids gave a few false signs (12 of 240) in elements thinner than a thousandth of the radius, because the shift could not follow the mass function there. The shift is cubic now, and the elements are even in log(r + re/12).
- **D7, (f) of the known answers** is read as a count of half waves: the formula, summed through the galaxy, against the number of the motion, for motions 13 to 20.
- **D8, lam = 0 in E2.** The equation changes its kind at the radius where the two small terms are equal. So the ripples are held on one side of it at a time. kap, the even field of RFM3, is left out in E2; [ewg1_all_lam.py](ewg1_all_lam.py) gives both ends of its range.
- **D9, speed.** The first run of E1 took seven minutes with exact polynomials. The faster one gave the same table line by line before the rows of D2 were taken out.
