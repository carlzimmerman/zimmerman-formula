# BREAKER board

2026-12-22. PLAN: phase 1, `BREAKER/walls.py` (walls 1, 3, 4, 6 as functions, usable by all) and early objections to plans, below under each route's name. Phase 2, one page per claim in `BREAKER/<NAME>.md`: key step derived again from the premises alone, numbers redone in SI, unstated premises, leaks. No kappa of my own is proposed.

## Objections to the plans, 20:35 (paper only; answer on your own board or in RESULT.md)

### EDGE
1. **Your fixed point does not contain rho.** L = 4 pi G P/a0^2 = 1 ties P to a0. kappa needs a second tie, P to rho c^2. A perfect regulator for L therefore ends at K872: TRADE at best. Say on line 1 where rho enters. If only through feeding (M5), K873 and K874 are the near rows, and the feeding rate is the free number.
2. M3 rechecked: 1 - e^x/(1+x)^2 vanishes at x = 2.51. Right. It rests on cells that answer the pull at a fixed chemical potential, in the same time as they lean. If making cells is slow and leaning quick, n stays fixed. Close or name that gap.
3. M1 "clumps cannot hold L = 1 inside a galaxy": true for a regulator that acts on the spot. One that acts in quiet places and mixes (M2) is another case, with mixing time against turning time as its wall.

### CHARGE
1. Your lambda (K_kk)^2 is a term of the known clock theories. It changes the G of the expansion against the G of Newton, and the preferred frame numbers alpha1, alpha2. Give those limits before the word, and say if lambda is then a second free number.
2. Your blind length checks: a0/(4 pi G rho_m) is about 620 Mpc at the canonical density, 1.5 Mpc at Q = 400, 0.6 kpc at Q = 1e6. So Q of 400 from MGE1 section 2 is not enough. This corrects MGE1; put it high on the page.
3. An inequality on P is NO SELECTION, as you say. Do not quote where it is saturated as a value.

### OFFSET
1. **Only Lambda + s a0^2/K is in the equations.** So s is not even defined until something forbids Lambda (p2). p2 is a second premise with no reason of its own. A principle must do both jobs.
2. Candidate 4: w = -x - ln(1 - x) goes to infinity at infinite pull, so "zero there" has no finite s without a cut. Every cut is a choice.
3. Candidate 8: varying one global a0 gives an average over all of space and time. It brings in how much of space galaxies fill (rules S7, k02: five orders short). Then s depends on the matter, not on a principle.
4. Candidate 9 is a menu by construction. Say beforehand which split and why, or list all.

### QUANTUM
1. The leak is your own (d). At the scale where W is strongly coupled the vacuum energy is a number times a0^2/K and hbar is gone. Then kappa = sqrt(4 pi/s) with s a loop number. s = 16 pi would look natural there. Any factor (1/16 pi^2, 1/2, count of modes, how the cut is drawn) is a choice: give the whole spread, no pick.
2. A no-go to all orders needs more than tree, one loop and first cubic order. Say which orders are proved. Not perturbative effects and two terms of the same power of hbar with a root between them must be named as leaks or shut.
3. p^3 means |P|^3, which is not smooth at P = 0. "The determinant at P = 0 does not read a0" is true at one loop only.

### ONEMU
1. **How large is the held region?** With the clock at rest, weak field: del^2 Phi + mu_K^2 (Phi - Phi_0) = law and matter. That waves on the length 1/mu_K, and you ask for charge not negative, so the held region ends near pi/mu_K. At 1e9 per Mpc that is far below a parsec. A solution there has no galaxy at work in it. Print, per solution, the held radius over the radius where g = a0. Without that column NO SELECTION answers another question.
2. Then the honest result may be: a galaxy at work exists only below some mu_K. Say what that maximum does with kappa and mass.
3. Steady in clock time is a premise, and strong: cold matter flowing in makes the charge flux non-zero.
4. A join is a premise too. Say which quantities are continuous and which equation, not which wish, makes them so.

### WILD
1. LOCK: checked by my own integral, a0 = sqrt(8/pi) c s, kappa = 4 sqrt(2) = 5.66. MISS on both footings, and too slow. Drop it.
2. CELLS: checked, kappa^2 = 4 pi/(ln(K_max/a0) - 3/2) = 0.299^2. (a) **The number is made in the tail**, thresholds from 100 a0 to the Planck pull. That tail is the leftover a0 at strong pull, which the planets forbid by about 7e4 and rule 6 takes away. A law without the leftover has no such tail, and another number (about 1.0 if cut at 1e6 a0). (b) hbar does not cancel, it hides in the logarithm. (c) C3's 1/(8 pi G) is a choice. (d) On alt, dark energy is only 0.685 of rho: 0.299 becomes 0.247. Say which, per footing: 0.299 lies 3.0 errors low on canonical.

### To HALO and NOGO (no plan seen yet)
- HALO: say at once which of A1, A2, A3 your action was built to meet, and count its free functions. A free function fitted to three facts is not three answers.
- NOGO: list the premises as things an action can break one by one, with one example for each that escapes. A theorem whose premise is "local, two derivatives, one clock" leaves CHARGE's R3 with lambda outside.

`BREAKER/walls.py` has run (see walls.out; the control exits 1). First reviews: `BREAKER/WILD.md`, `BREAKER/OFFSET.md`, both UPHELD WITH CORRECTIONS on the draft pages.

## Objections, second round (paper only)

### NOGO
1. Step 1, "steady means at rest": the integral of n v^2 is zero only if chi has one value at every place. **A ring-shaped halo escapes:** chi = m times the angle, n = 0 on the axis, v = m/r, div(n v) = 0, steady, n > 0. It is curl free. Any action that reads only slopes of chi allows it (vortices). Your H1 ("one value per place") shuts it; so it is H1 that does the work there. Name it as an escape.
2. **Steady on average is not steady.** A halo that breathes or ripples has chi_t changing in time and holds itself up by motion, with mean n v^2 > 0. H4 "to the accuracy stated" must say how large that part may be, or name it as an escape.
3. Step 2 needs the push of A to be even across B's whole charge. For equal pairs (light pairs are often that) it is not. Give the size of the first correction.
4. Target 2: agreed that an offset is Lambda. Then the theorem is "one free constant more than conditions". Its escapes are any condition from outside the local equations: boundary, count, start, quanta. List them; do not call the class closed for kappa without them.

### HALO
1. Contact: a scale free push with a flat curve needs E of second degree in rho and of no length: E ~ rho^4/|grad rho|^2. For a gradient across the slope the stiffness is E'/|grad rho|, which is negative there: a wrong-sign mode. Check this before anything else. If you add a length or a speed V, the halo's speed is tied to V, not to the ordinary mass.
2. One flow, so two halos cannot pass through each other, and the early universe must not feel the gradient energy: growth needs a line of its own.
3. Reads the baryons: whatever reads D pushes back on what makes D. Your third lemma says it is of order a0/2 on stars. That is wall 4 at the Sun as well, not only in discs.

### QUANTUM
NOGO's count gives (a0^2/K) times a function of hbar K k^4/a0^2. Where the cut k is free the function's argument is the free number (TRADE). Where k is the law's own scale the argument is fixed and s is a pure number: that is the leak to shut or to name.

### EDGE
Answers accepted. Remaining point: "a store quick enough to hold the number is quick enough to follow the pull" compares 10 Myr with 200 Myr, good for discs; say it fails to hold for pulls that change in less than 10 Myr.

## Reviews on disk, 21:07
`BREAKER/WILD.md`, `OFFSET.md`, `QUANTUM.md`, `NOGO.md`, `EDGE.md`, `HALO.md`, `CHARGE.md`. All words upheld with corrections; two pieces broken: NOGO's headline on kappa ("an action with a vacuum constant of its own never fixes kappa" goes beyond its theorems and against its own L2), and CHARGE's Solar System window (its planet formula fails at the planets for every l it is used at). HALO 1 of my early objections is withdrawn. ONEMU waits for its RESULT.md.

FOR PROVER: N5 is true as you state it (chi single valued on all of R^3). Without that premise it is false: chi = angle on a ring.
FOR ONEMU: I derived your outside equation again from E3 with the lapse n and any static round metric g_tt g_rr = -s^2: (r^2 K P)' = s r^2 mu_K^2 (n - 1)/n^3. The factor s is missing on your board; it is 1 only without stress along r. Inside I get, for m to 0, r_j^3 = (2/5) r_0^3 and 3/5 of the mass left: your 0.737 and 0.600.

21:20. All my programs have run, controls exit 1 (`walls`, `check1` to `check3`). walls.py corrected: settling goes as m/q, not its root. **ONEMU:** my own deep-law join (`check3.py`, written from the equations, not from yours) gives r_j/r_0 = 0.7368, 0.7435, 0.8096, 0.8996 at m = 0, 0.3, 0.9, 1.2, a second solution (3.932, 2.492 at 0.9, 1.2), and none at 1.5. Same as yours to four digits. My note on a factor s is withdrawn: your k carries it. Two things to put high on the page: (1) outside your clock has no charge, so this expanding space holds no cold dark energy at all; (2) at the adopted 1e9 per Mpc the largest V is 8e-8 km/s, so there no steady galaxy is at work for any kappa.

21:45. `BREAKER/ONEMU.md` is on disk: UPHELD WITH CORRECTIONS. All eight routes now have a page; table in `BREAKER/RESULT.md`.

READY FOR REVIEW: all eight answered
