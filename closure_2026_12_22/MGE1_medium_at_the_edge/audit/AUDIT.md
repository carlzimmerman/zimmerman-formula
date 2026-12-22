**CONFIRMED WITH CORRECTIONS.** The word SHAPE ONLY stands on both footings and kappa is NOT derived. The algebra, signs and numbers are right. Six sentences claim too much or are wrong, and one stronger argument is missing.

Independent review of MGE1, 2026-12-22. Own derivation first, then the lane's files. `python3 audit.py` repeats the numbers (`audit.out`). Information only; adopts nothing; footings never pooled; kappa = 1/2, 5.41 and L* FITTED. The Lean files were read, not recompiled.

## What holds
- **Signs and factors.** A piece leans towards the pull by (kT/f) x/(1+x). That gives mu = 1 - 4 pi G P/g = 1 - L/(1+x), L = 4 pi G n kT/a0^2. The energy route agrees: the medium's term is (a0^2/8 pi G) times -2L[x - ln(1+x)], so 8 pi G in the energy becomes 4 pi G in L.
- **Numbers.** 14.3 / 11.8 Gyr, 0.141 c, 2.05, 82,000 / 56,000, 0.007 Msun/pc^3, 148 / 178 km/s and sqrt(2) all come back.

## Corrections, most important first
1. **"The one further choice is that the heights are one-sided" is wrong.** There are at least three more besides L = 1:
   (a) the floor turns with the pull;
   (b) heights are counted from the undisturbed mean height. Without that count an extra term as large as a0 itself appears, and the equation has no solution when Newton's pull is below a0. For a turning floor this is not a harmless constant;
   (c) the temperature is held fixed by some heat bath. Without one the function is another: 0.433 instead of 0.500 at x = 1, even at its own edge.
   *Change to:* "The further choices are a one-sided floor that turns with the pull, heights counted from the undisturbed mean, and a fixed temperature. Given these and L = 1, the shape follows." The same limit applies to "Nothing here is inserted from the law except L = 1" in the criteria; note it in RESULT.md, leave the frozen file alone.

2. **The settling time was assumed, not shown, and the wide conclusion rests on it.** s/a0 is a crossing time. The lane does not show that a stiffer hold or more friction could not be faster. It can be shown. For pieces in thermal balance whose inertia equals their weight, under any holding force and any friction, the lean after time t is at most g t^2/2 for a weak pull. At the edge the lean needed is g/(4 pi G rho_m), so the full answer takes at least sqrt(2)/sqrt(4 pi G rho_m) = 20.2 / 16.8 Gyr. In 1 Gyr at most 0.24 / 0.36 per cent of it can appear.
   *Change:* add this argument, and limit "a medium that acts only through its weight" to "a passive medium in thermal balance, with inertia equal to its weight, answering a weak pull". A driven medium is not covered.

3. **The settling is slower than stated at weak pull.** At the edge the medium's own weight nearly cancels the restoring force, so the rate drops by 1 - 1/(1+x)^2. My simulation with friction near its best value: 63 per cent of the answer takes 2.7, 8.3 and 23 times s/a0 at x = 1, 0.3 and 0.1. *Change:* call s/a0 the shortest scale, not the settling time. The 82,000 / 56,000 are then lower limits by a wide margin.

4. **"Galaxies are younger than the settling time" does not follow on alt.** 11.8 Gyr is less than the age of the oldest galaxies, and 14.3 Gyr is only just more. *Change to:* "galaxies turn and change in far less than the settling time", or use the 20.2 / 16.8 Gyr of finding 2.

5. **Gate E: "1 part in 1000" is not the frozen test.** The criteria ask for the *pull* within 10 per cent. With Newton's pull held fixed that allows L from 0.9979 to 1.0019, about 1 part in 500. 1 in 1000 is for the coefficient mu at fixed x. *Change to* "1 part in 500 (1 in 1000 for the coefficient)". FAIL stands.

6. **Gate E: the runaway is not shown.** In this model the number of pieces per volume is fixed and the lean is bounded. For L slightly above 1 the energy has a minimum at x = L - 1: the medium settles with a pull of its own of (L - 1) a0 and stops. "Collapse makes it denser, so L runs further from 1" needs moving floors, which the model does not have. *Change to:* "Nothing in the model brings L back to 1; if the medium could also gather, L would rise further."

7. **Gate H: "at every radius" and "never opens" hold only where the curve is flat.** sqrt(2) is exact for density s^2/(2 pi G r^2). In a halo with a core the pull over the scale falls to 0.33 at the core radius r0 and 0.03 at r0/10, and the scale is constant within 0.04 dex there. In a cusped halo the ratio is 0.63 at a tenth of the scale radius. So the weak-pull part does open inside. The frozen gate names a flat-curve halo, so FAIL stands. *Change to:* "In the flat part of a halo ... sqrt(2) apart at every radius". Say that cores were not tested; each would still give its own a0 (halo-made a0, K135, K265).

## Lean
- All 14 theorems state what the header says, and the altered copies are fair. `any_kappa_F` is an opposite claim rather than a small alteration; harmless.
- Missing: no theorem links -kT ln(sum over heights), with the count from the undisturbed mean, to the energy in `energy_slope`, nor fixes L = 4 pi G n kT/a0^2 with the 8 pi G. The criteria promised every statement used in gate M. *Change:* add that theorem or list the gap.
- `settling` is only the identity s/(s w) = 1/w. That s/a0 is a settling time is a premise; say so. `halo_never_opens` assumes the flat-curve density; its name says more than it proves.

## Small
- The spring control misses mostly in its size (0.37 at weak pull), not only its shape. Rescaled to 1 at weak pull it still ends 2.2 times too high at x = 30, so it remains a valid control.
- The simulation tests only the average over an exponential, not a medium with gravity. Say so beside "simulation within 0.5 per cent".
- The opening line "No independent review yet" can now point here.
