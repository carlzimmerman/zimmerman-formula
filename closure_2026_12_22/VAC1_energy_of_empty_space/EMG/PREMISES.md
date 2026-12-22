# EMG premises, written before the program (2026-12-22)

**Not blind.** By hand beforehand: the ceiling of a halo of 1e12 solar masses at concentration 8 gives 7.4e-11 m/s^2 (kappa about 0.40 canonical); V200^4/(G f_b M) at 1e12 gives about 4e-11; with a fifth of the ordinary matter kept about 2e-10. Also known: K135 (0.737 / 0.612) and Kaplinghat and Turner's 1e-10 (M/1e12)^0.1 m/s^2. So the size was known to come out near.

## In plain words
Gravity is Newton's. No law is added. The extra pull is the pull of ordinary cold halos of cold dark energy, grown from the first ripples. a0 is then a summary of halos, not a constant.

## Premises
1. Ripples: A_s = 2.1e-9 at 0.05/Mpc, tilt 0.965; h 0.674, matter 0.315, vacuum 0.685, ordinary 0.0224/h^2, 2.7255 K. Transfer function: Eisenstein and Hu 1998 without wiggles. Growth: standard.
2. Formation and density: the model of Ludlow and others 2016, equations 6 and 7 (mean density inside the inner radius = C x critical density at the time when that mass was first together in pieces above f of the whole; C = 650, f = 0.02). C and f come from simulations of gravity alone.
3. Profile: NFW. No contraction by the disc.
4. Cooling: gas of hydrogen and helium only, at the halo's temperature, spread like the halo; what can cool within the age of the universe becomes the galaxy. No winds. Rates of collisional equilibrium.
5. Disc: thin, exponential, scale R_d = 0.05 r200/sqrt 2 (Mo, Mao and White 1998, spin 0.05, no loss of spin).
6. Halos at 10^11, 11.5, 12, 12.5, 13 solar masses, equal weight in the log.

## Three readings of a0, all reported
- **E (primary):** form B has halo pull = ordinary pull at b = a0/3. So a0 = 3 x the pull at the radius where they are equal.
- **F:** V^4/(G M) with V the total speed at 5 R_d.
- **C (ceiling):** in form B the extra pull tends to a0 where b is large. An NFW halo has a largest pull 2 pi G rho_s r_s at its centre. a0 = that. No ordinary matter enters.

## Discrete choices I allow myself
Reading E (named above) and "all gas that can cool" (no winds). Everything else is reported as a variation, not as a choice after the fact.

## What would make it fail
Kappa from E outside 2 errors of LCK3 (0.350 to 0.562 canonical, 0.289 to 0.465 alt); readings E, F and C disagreeing by more than 0.15 dex (then there is no one a0); slope with mass above 0.1; spread of the radial relation above 0.06 dex.

## Repairs planned, at most three
R1: star mass by counts of galaxies in place of cooling (measured; best word CONDITIONAL). R2: reading C alone. R3: decided after seeing what breaks.

## Correction, 2026-12-22, after the first runs
Reading E above has a slip: form B has halo pull = ordinary pull at b = a0/**2**, not a0/3 (4b^2 = b(2b + a0)). The Lean check found it. The same slip had put g^2 = b^2 + b a0 in place of form B into the first draft of `emg3.py`. Both are repaired; a0 of reading E is now 2 x the pull at the equal point. First runs gave E = 0.399 / 0.331 (inside the window); repaired E = 0.266 / 0.220 (outside). The repair was made because the algebra was wrong, and it goes against the route.
Also after the first run: the check on sigma8 now compares with 0.826 (CAMB, same inputs, no neutrino mass) in place of 0.811 (with neutrino mass); the transfer fit is 1.2 per cent high.
R3 was chosen after R1 and R2: does the freeze-out of growth (the last halos ever to form) fix the number?
