# CCT1 departures and choices

The [page](FROZEN_CRITERIA.md) (3e8d444f62) was not touched. 2026-12-24.

- **D1, the window's bodies.** The page's list holds 1e12 Msun of ordinary matter with all its calm charge at z = 10. Nothing in the theory or on the sky makes such a body, and I put it in without thinking. It decides H3. The list stays as frozen, and so does the word; [RESULT.md](RESULT.md) says what the other bodies give.
- **D2, known answer 2, my hand solution.** First run: the condition I wrote for q had no root. Worked out again (it is in the program): q = pi. The program's own number had not been seen by then.
- **D3, H4's algebra.** The first run said FAIL because sympy did not see that two forms are the same. They are now compared in numbers (25 digits) at a point. The equations did not change.
- **D4, sizes of bodies.** Half-mass radius 6 kpc x (M/1e11)^0.3; the page gives none. It enters the floors of c_a by a few per cent only, since they come from the outer halo.
- **D5, stirred charge on the patches:** 0.3 of the calm density; the page gives none. Beyond the calm edge there is ordinary matter alone.
- **D6, H5(c).** The first two forms of the program followed the clock's ringing, up to 1e8 turns in a Hubble time, and did not end. Now the ringing is taken out by a repetition whose error is printed, and c_a = 0 is read as the limit from 1e-4, 1e-5 and 1e-6. The ringing itself is followed apart, where a program can follow it.
- **D7, H5(a)** is not run in an expanding universe; it is the statement that a gravity wave leaves N and theta even, and the two waves of the patches.
- **D8, round ripples at l = 0** leave out an even pi' (it only renames time).
- **D9, H5(c), long ripples.** At 1000 Mpc my first number for what c_a does, 150 times c_a of the growth, was a hundred times the second worker's 1.5. Two causes, both mine ([cct1_compare.out](cct1_compare.out)): I read the density on the clock's slices, which shift with c_a; and I started in the direction that grows at z = 1000, which for long ripples holds a part that fades. On slices at rest with matter, started earlier, the two ways agree at every length. The claim passes either way. What is left in the plain growth, 0.1 per cent, is the second worker's start: its program moves z = 1000 to its nearest step. With one start both give 793.3517.

Termination line: CCT1; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L\* FITTED; footings never pooled.
