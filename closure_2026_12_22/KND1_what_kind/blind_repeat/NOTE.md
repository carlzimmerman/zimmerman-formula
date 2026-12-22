# KND1 blind second program

Written from FROZEN_CRITERIA.md and the catalogues only. Information only; adopts nothing; kappa = 1/2, 5.41 and L* are fitted numbers. Footings never pooled. All numbers are in knd1_blind.out and knd1_blind.json. Run `python3 knd1_blind.py all`.

## Method
Lone hosts and pairs as in RBS1, over the whole DESI file. Speeds: likelihood fit with one slope e and eight floor shares. Law: projected isotropic Jeans integral in the field of a point mass. Errors: 300 draws of the hosts (200 in the rows), with the MaNGA galaxies (S and W) and the number profile drawn again each time. Lines of 2 sigma are the 2.3 and 97.7 per cent points.

## Result
- Hosts with companions and a central speed: 2,731 red, 704 blue; pairs 4,626 and 959. (To 450 kpc: 3,439 and 921 hosts, the frozen count to within one.)
- e = 0.626 +- 0.093.
- Canonical: X0 2.25 [1.62, 3.04], X_S 1.14 [0.79, 1.64]. Alt: 2.26 [1.62, 3.06], 1.14 [0.78, 1.64].
- **Word 1: CENTRAL SPEED CARRIES IT, both footings.** FRAGILE: v without calibration gives SHARED (X_S 1.41 [1.02, 1.94]). Every other frozen row that was run keeps the word.
- Canonical: N 2.80 +- 0.19 / 1.25 +- 0.19, W 2.06 +- 0.05 / 1.13 +- 0.07, R 0.74 +- 0.20 / 0.12 +- 0.20 (red / blue). **Word 2: WEIGHING CLOSES IT, FRAGILE.**
- Alt: N 2.35 +- 0.16 / 1.04 +- 0.16, W 1.98 +- 0.04 / 1.07 +- 0.07, R 0.37 +- 0.17 / -0.03 +- 0.18. **Word 2: CANNOT TELL**, only because the best R_blue is 0.03 below zero; also changes in rows.

## Choices, and one change after a look
- **Changed after seeing numbers.** The first headline used one common number profile for both colours: X0 2.80, X_S 1.43 [0.98, 2.08], word 1 the same, word 2 CANNOT TELL on both footings. RBS1's rule asks for one common profile only if the colours agree within 2 sigma. They do not (slopes differ by 4.6 sigma, ring shapes chi2 36.6 for 9). So each colour now has its own. The common profile is kept as a row.
- Profile: double power law with the break at 150 kpc (80 and 300 change N by about 0.02), wide priors, ten rings from 30 to 450 kpc, all hosts, pairs not divided by the host's own count.
- The matched row compares the matched X with the unmatched X0, same draws.
- Not run: Wisconsin star masses, g - r cut, beta, two-body force. So FRAGILE is judged on fewer rows than the frozen file lists.

## Controls
Planted e 0.35 came back 0.366, ln X_S 0.606 came back 0.578; errors cover 74 and 68 per cent. Planted W exact. Calibration half test 0.99 +- 0.19 (blue), 1.00 +- 0.05 (red). Twins reach their own word in 95 (carried), 94 (kept) and 54 per cent (half: WEAK TEST).
Two did not pass as worded. Shuffled speeds gave e = 0.060 +- 0.016 on 40 mocks: the shuffle inside mass cells keeps the trend of S with mass; with that trend removed it is -0.018 +- 0.017. DESI less Wisconsin star mass is -0.11 dex for red and 0.00 for blue, beyond the 0.05 dex line of KA5; if that line means equal scales for hosts and MaNGA, it passes (0.005 dex apart). All lone hosts gave N 2.90 / 1.21, not 3.08 / 1.28 within 0.05; this is another program with its own profile.

## Doubts
See the side checks in the output. The chief ones: the slope rests on red galaxies alone (blue alone 0.16 +- 0.29); star-mass error that goes with central speed acts the same way (0.18 dex of it would make the whole slope; the difference between the two catalogues gives a fifth of it); W is mass that follows light and holds the inner gas too; the word in part 2 hangs on the sign of R_blue, whose error is 0.2.
