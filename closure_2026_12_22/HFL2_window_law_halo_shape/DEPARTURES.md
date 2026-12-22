# HFL2: where the run left the frozen text, and slips that were caught

1. **K2 failed as frozen and was reworded** in `AMENDMENT_1.md`, committed alone before any prediction for a real sample was computed. A round galaxy of finite size does not give the point-mass signal in the window law; I had overlooked that my own hand formula says so.
2. **Two soft windows added** in the same amendment, as information.
3. **Three versions of the ball solver did not work** before the one used: a double difference in height that lost its digits far out, a rewriting that divided by empty balls, and a first split between small and large balls whose upper limit was too low. All were caught by K1 to K4 on
   test galaxies, before the amendment.
4. **The soft solver at first left out windows smaller than a thirtieth of the distance.** K1 failed for S-poisson (1.6 per cent). They are now added from the slope between a thirtieth and a fifteenth. This moved the test galaxy by 2 to 8 per cent and came before any real sample.
5. **The sign mutation of the soft solver first passed:** its K1 compared two numbers that both had the wrong sign. K1 now also asks that the galaxy's own quadrupole comes out positive, as the ball solver's K1 did from the start; the mutation fails.
6. **Brackets of T(178) for blue galaxies.** In one bin a variant changes sign, so ratios do not exist; there the brackets are differences added in quadrature. No other member needs this.
7. **Quality of the T members.** The reach is fixed at 50 and 15 r_M for all masses, as frozen; the switch is spread over 10 per cent in mass either side.
8. **The question what the rest of the mass must look like** (`hfl2_rest.py`) is HFL1's P2 asked again under this law. It was not frozen here and decides nothing.
