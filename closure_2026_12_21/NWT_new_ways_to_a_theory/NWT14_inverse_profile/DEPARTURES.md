# NWT14 departures from CANDIDATES.md

- **D1 (method).** The least-squares programme is solved by column generation with one hull per capped mass, not by one large non-negative fit.
  "Free" amounts carry a ceiling of 1e8 M_b in the certificate, so floors for the free sets (PF, P1) are loose, some far below zero. No word
  rests on them. The floors of the strict sets are tight to 0.4 or better.
- **D2 (after the numbers).** The primary set P1, read by the letter, has almost no content for reading B: thin shells of any amount beyond
  r_ta fit any 48 points exactly (chi2 0.00), even the halved data of the MUTATE, because the harness reads the model at single radii. So the
  strict set P0 (at most 5.41 M_b, all inside r_ta) is printed first, and the MUTATE is judged on it. P1's word is still printed.
- **D3.** G13a was first planned for 20, 30 and 40 rho_crit. After B30 was seen to fail (+3.62, +3.12 canonical) the 20 and 40 runs were
  dropped and B60 was added; it passes. The density is FITTED. One line of another lane's G13a log appeared in a shared temporary folder; it
  was not used.
- **D4 (own error, found by the lane's own cross-check).** The random restarts of the reading A search could start outside the allowed set and
  be returned unchanged. It gave 137 and 116 for "whole share inside r_ta", below the certified floor 279. Fixed; every start is now put
  inside the caps, and the script checks that no true value lies under its floor. Only the whole-share rows changed.
- **D5 (added after the first numbers, information).** Smooth sets at 0.10 and 0.05 dex, "each mass free" at 0.30 dex, the whole share
  inside r_ta (P0E), the table of fractions, the second lensing stack in `nwt14_harness.py`, and `nwt14_check.py`.
- **D6.** The first planted-shell control put shells of every mass at every mass's radius (chi2 2e3). The plant was wrong, not the solver. Fixed.
- **D7.** Smooth profiles start at 0.06 r_ta (17 to 170 kpc by mass) instead of 0.11 Mpc. SPARC is then graded on the profile itself. The
  thin-shell profiles do start at 0.11 Mpc, beyond SPARC's last point (108 kpc).
- **D8.** Reading A over unrestricted thin shells was not searched. Its smooth members already settle the word.
