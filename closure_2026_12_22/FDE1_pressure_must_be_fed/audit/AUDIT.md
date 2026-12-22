# FDE1 audit

**Verdict: CONFIRMED WITH CORRECTIONS.** Arithmetic, feeding solution, Lean and frozen words reproduce. Several words are narrower than they sound; two ways out are missing or understated. kappa stays FITTED; nothing here sets P.

## What holds

- s = 2, 14/3, 5 and 23.256 (heavy), by my own quadrature. "No net pressure where bound" is right in general relativity for a steady bound system (von Laue), if the holding tension is counted.
- The bound on 1 + w, and dividing by 0.685 for alt.
- The four constant-w values match Table 5 of arXiv:2503.14738v3 (read through a page reader).
- Part F with another integrator: same kappas to four digits, eta -1.28 to -1.31. FAIL stands. The closed form does not cover s = 14/3.
- Both Lean files compile, standard axioms, no unproved step.

## Corrections

1. **"s >= 2 always" is too strong.** It needs a constant holding force, classical heat, rest energy counted and no negative binding energy (A4). With the constant force kept, a height without a moving carrier (an internal ladder) costs 1, so 1 + w >= 0.020 canonical, 0.029 alt at 1/2. Say: "s >= 2 for moving pieces held by a constant force, all energy counted".

2. **W's words hold only if dark energy pays, and only with the microwave background.** DESI's w assumes cold matter that keeps its amount. Put this beside the word. Table 5 without the microwave background gives -0.914 +- 0.040, -0.866 +- 0.052, -0.872 +- 0.039: no case is then more than 1.5 errors off.

3. **Some words sit on their lines; mark them FRAGILE.** At 1/2: canonical s = 14/3 is EXCLUDED by 3.04 against 3; alt s = 2 is STRAINED by 2.04 against 2, canonical s = 3 by 2.10.

4. **W2: constraint right, Gaussian weak in the tail.** w is linear in a, so the two ends suffice; my minimiser agrees. But the Gaussian puts a cosmological constant at 9.4, 9.2, 14.4, 18.8; the paper's fits give 12.5, 10.7, 17.4, 21.0. In the microwave set the best allowed point has constant w, so Table 5 checks it: canonical s = 2 at 1/2 costs about 4.6, not 1.86. PRICE LOW survives there (one set above 4). It is **not safe** at 1/2 for canonical s = 3 (Pantheon+ 3.96; microwave set about 7.8) or alt s = 2 (3.73; about 7.5). PRICE HIGH for s = 14/3 stands.

5. **Missing: the medium need not be fed (A2).** Unfed, a bound medium thins like matter at fixed heat per piece, so a0 goes as a^(-3/2). Between z = 0 and 1 that is eta = 1.79, just **inside** the lane's own range, 0 to 1.82 (s = 14/3: 2.08, outside). It costs the expansion nothing: it is a fixed share of the matter. So write "must be fed **if a0 is to stay constant or follow dark energy**".

6. **Cold part pays: the background claim is exactly right for constant P.** Cold density plus s P thins as matter. Shares, times and section 4 reproduce, but:
   - the shares are of the original cold part. Of what is left today, at 1/2, they are 11, 27, 34 per cent canonical and 18, 46, 60 alt;
   - for s = 14/3 the cold part **spent** is 23.9 / 34.9 per cent (canonical / alt), not the 20.5 / 29.9 held.

7. **The growth numbers do not stand.** They leave out the loss term, and for s = 14/3 remove 4 P instead of 14/3 P (alone: 1.15 / 1.67 per cent, not 0.98 / 1.44). If the loss follows local expansion, cold plus s P is conserved everywhere and growth is unchanged: **zero**. If the loss is even everywhere, ripples are lower by 1.7, 3.9, 4.2 per cent canonical, 2.5, 5.7, 6.1 alt. Write "0 to about 6 per cent, depending on the rule".

8. **"Enough until 2.14 times today's size" misleads: it is a mean.** Space grows mostly in voids, so the medium must be made there, from original matter above 0.10 to 0.37 of the mean. Deep voids are near 0.1 to 0.2: s = 14/3 and 5 fail there **today**, s = 2 is marginal. A rough log-normal estimate puts 10 to 40 per cent of space below the need for s = 14/3 and 5. So P is not the same everywhere, or the cold part cannot pay alone. This is the main objection to the escape. Also left out: what turns cold matter into heat at just the right rate, and who takes the momentum.

9. **Lean certifies the averages and the algebra, not the cost.** No theorem states s >= 2 or 14/3; zero net pressure and the adding up are prose. `price` takes the split and "the rest is not negative" as hypotheses; `cold_pays` assumes the loss rate; the link of `feeding_solution` to cosmic time is prose. Nothing is hidden.

10. **What sets P? Nothing.** If the cold part pays, the expansion does not limit P, and the ceiling on kappa goes too. The a0/c number depends on today's dark share, so it is not a constant.

## Suggested lane word

PRESSURE HAS A PRICE, **if dark energy pays and a0 is to stay constant or follow it**. PRESSURE NOT FIXED.

Scripts and outputs: `audit_pieces_w`, `audit_feed`, `lean_main.txt`, `lean_twins.txt`.
