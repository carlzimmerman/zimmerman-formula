# SYN13 lead check: CONFIRMED

| number | lane | lead (`check13.py`) |
|---|---|---|
| clean minus sham, 0.5 to 1.1 Mpc, canonical / alt | +0.018 +- 0.022 and +0.014 +- 0.017 / +0.019 +- 0.022 and +0.014 +- 0.017 (two catalogues) | +0.014 +- 0.021 / +0.015 +- 0.021, on a third stack (KSY1's per-lens sums, random points subtracted) with my own level fit and errors |
| the same with one model for both lists | not given | +0.012 / +0.014: the result does not come from the models |
| 1.3 to 2.7 Mpc | clean and sham drop alike | the same: +0.024 +- 0.046 / +0.025 +- 0.046 |
| form B chi2 before and after, line 73.68 | 199.1, 200.9 / 195.8, 197.9 | the same from the stored curves, own chi2 |
| law alone | 127.0, 131.3 / 95.1, 100.8 | the same |

- The clean list is exactly the lenses without a missed neighbour. That list was counted independently twice (`count13.py`, and the GAP1 session).
- The blank galaxies do sit around the lenses: my own count of 8,000 lenses finds an excess of 4.8 +- 0.4e10 Msun of stars in blank galaxies within 3 Mpc comoving, against 7.3 +- 0.4e10 in the counted ones. The lane sums over another range, so only the sign and the rough size
  (blank ones add about two thirds to the excess) can be compared. It is real mass and it moves the row by 2 in chi2.
- MUTATE (clean signal halved beyond 0.45 Mpc) exits 1.

Not repeated: the model curves themselves and the counting code behind them, the recount for the 40,667 host-free lenses, and what Brouwer et al. used for masses. This clears the blank star masses, not the isolation of the lenses.

Information only; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
