# SYN25: an equation for the holder. It does the holding, with two things put in by hand: AN EQUATION THAT STRAINS, both footings

2026-12-22. Rules: `../FROZEN_CRITERIA_SYN25.md` (2dfd569f8a, committed alone before any program). Departures: `DEPARTURES.md`. Information only: adopts nothing, moves no gate word. kappa = 1/2, 5.41 and L* are FITTED. Canonical and alt are never pooled. Cold dark energy, never a particle: the bodies in the programs follow a field component.

## In plain words

- **The question.** Something must pull a galaxy's halo of cold dark energy onto the law and hold it there. SYN24 could only give that something a free return time. Is there an equation for it?
- **The answer.** Yes, one that works, but it is not derived. The push is form B's own (the action's hold equation, unchanged). Two things are added by hand: the push acts only inside one halo, and crossing streams of one halo line up quickly.
- **It needs no return time.** The time follows from the push: about 0.2 Gyr for a swing at 10 kpc in the Milky Way, 0.6 at 20, 7.6 at 100.
- **It needs hardly a number.** The strength alpha of the lining-up must be at least about 3. Above that nothing depends on it, up to 100, where a halo has in effect one speed at each place.
- **It passes the test it was built for,** but that test is weak: an ordinary halo passes too.

## The equation

For the held charge rho_a of one galaxy's halo a, with mean speed V_a at each place:

    d(rho_a)/dt + div(rho_a V_a) = 0
    lap Phi = 4 pi G (all matter and all charge)
    div[ grad Xi_a / (1 + |grad Xi_a|/a0) ] = 4 pi G rho_a
    dv/dt = - grad Phi + grad Xi_a - alpha sqrt(4 pi G rho_a) (v - V_a)

Stars, gas and free charge feel - grad Phi only.

## Part 1: on paper (Lean, `lean/`)

20 statements compile, none weakened; 20 false twins fail. Proved for the round case: at rest the pull obeys g^2/(a0+g) = g_b, and the other way round; a shell round a point mass has one rest radius and is pushed back to it from both sides; the lining-up keeps momentum and only takes energy; the swing time is sqrt(X/2) round-orbit times. Not proved: anything out of round, or that a start gets there. `lean/PROOFS.md` lists the limits.

## Part 2: does it bring a halo to the law?

12 starts on each footing: three galaxies (1e9, 2e10, 1e11 Msun), each with a hot halo at the right size, squeezed to half, stretched by 1.5, and with twice the charge.

| alpha | canonical, settled of 12 | alt | largest miss at the inner six of eight radii, start B left out |
|---|---|---|---|
| 0, 0.1, 0.3 | 0 | 0 | 0.8, 0.6, 0.35 dex |
| 1 | 0 | 0 | 0.03 |
| 3 | 7 | 7 | 0.02 |
| 10 | 9 | 9 | 0.01 |
| 100 (added later, no vote) | 9 | 9 | 0.01 |

**IT SETTLES IN PART,** on both footings.
- **What fails at 10:** only the squeezed start B. There the halo's own field is above a0, and the push has no solution, so the equation does not cover it. In the program such a halo is blown out. In a second reading of start D (see the blind repeat) that start is too dense as well, and 6 of 12 settle. Squeezed only as far as the equation goes (added, no vote) all three galaxies settle on both footings.
- **alpha = 1,** the size I had called natural, is too weak: the halo is on the law inside but loses charge at its rim before it has cooled.
- **Turning motion must go too.** With friction on the inward motion alone 0 of 12 settle. That repeats CLF6's finding by another road.
- **Time.** From the stretched start all eight radii are on the law after 1.4 to 2.4 Gyr at alpha 10 and 100.
- **Reach (added, no vote).** Held charge that starts at rest at 2, 3 and 5 times its final distance is on the law after 3 to 5, 5 to 8 and 10 to 12 Gyr. So the charge must come from nearby.
- **How sharp the test is.** Not very: with the push cut by 10 per cent it still passes, cut by 30 per cent some cells fall, cut by half all do.

## Part 3: the drift of the Milky Way

Measured: 32 +- 4 km/s. Forecast error 4.1 / 4.9 km/s. The other two columns are the two other ways of fitting.

| km/s | canonical | plain | line of sight | alt | plain | line of sight |
|---|---|---|---|---|---|---|
| alpha 0 | 27.9 | 21.8 | 29.3 | 27.0 | 21.5 | 28.2 |
| 0.3 | 27.7 | 21.6 | 28.9 | 26.7 | 21.5 | 27.8 |
| 1 | 27.6 | 21.5 | 29.0 | 27.0 | 21.6 | 28.1 |
| **3** | **27.3** | 21.7 | 28.7 | **26.9** | 21.7 | 28.4 |
| **10** | **27.9** | 22.1 | 29.4 | **27.9** | 22.6 | 29.4 |
| 100 (added, no vote) | 28.4 | 23.1 | 30.2 | 29.6 | 23.5 | 31.1 |
| whole halo free | 30.7 | 24.8 | 32.4 | 32.0 | 25.9 | 33.6 |

**MATCHES on both footings,** at every alpha and with every way of fitting (at most 1.8 errors off). The word is not FRAGILE by the frozen rule, though the plain fit comes close to the line (blind repeat: 2.0).
- **Why it works where a quick holder failed:** the push is weak where the Clouds pass. A swing there takes longer than the passage, so the outer halo is left behind almost as a free one is.
- **The halo stays on the law.** After the passage the Milky Way's mass inside 10 and 20 kpc is within 1 per cent of the start, and 4 and 6 per cent above it inside 50 and 100. The Clouds keep their own halo (8.1 against 7.9e10 Msun inside 50 kpc on canonical); with one common clock a companion would lose it (MBF).
- **Weak spot:** the drift is nearly the same with and without the holder. It allows the equation; it does not support it.

**Checks, all passed.** A lone Milky Way with alpha 1, 3 (alt) and 10 for 3 Gyr drifts by at most 0.5 km/s and keeps its mass inside 20 to 200 kpc within 1.4 per cent. Momentum and centre of mass hold within 1.3 and 0.3 per cent. At alpha 3, half the step, a quarter of the tracers and another random draw give 27.7, 28.0, 27.8 on canonical and 27.1, 27.4, 27.1 on alt. Free halos start on round orbits here (30.7 / 32.0); with SYN23's start they gave 27.6 / 26.4, so the start alone is worth 3 to 6 km/s.

## The blind repeat

A second program, written from the frozen page alone (`repeat/`), did part 2 for 2e10 Msun and part 3 at alpha 1 on canonical.
- **Part 2:** where both programs used the same start (A, B, C) the word is the same in 9 of 9 cells on each footing, and the pulls differ by at most 0.04 dex. Start D also gave the same words, but it was not the same start (below), so it does not count as agreement.
- **Part 3:** 26.8 km/s (three runs) against 27.6: 0.9 errors from the measured drift, MATCHES. Its plain fit gives 20.7, 2.0 errors off, right on the line of STRAINED; mine is 1.8 off.
- **It found that my page can be read in two ways.** Start D says "at the law's radii with twice the charge". I took the radii at which the doubled charge rests; the repeat took the radii of the single charge. In its reading the halo's own field is up to 1.8 a0 at the start, so the equation has no solution there, and the halo is blown out. I ran that reading too: **no D cell settles, and the count at alpha 3, 10 and 100 becomes 6 of 12** on both footings. That is the lowest count that still reads IN PART.
- **Its main objection is fair:** part 3 starts from a halo already at rest on the law. It shows that the equation carries such a halo through the passage, not that it put it there.

## The word

**AN EQUATION THAT STRAINS,** canonical and alt. The frozen page asks for all 12 starts for the better word; 9 settle, or 6 in the other reading of start D. Every halo that starts inside the equation's own limits (own field below a0) settles at alpha 10 and 100; those that start well outside them (1.4 a0 and more) do not settle, and most lose nearly all their charge.

## What it costs, and what is still missing

1. **A clock for each halo.** Form B's rule 1 says one clock field. Here each halo has its own. The record asks for it: with one clock, pairs of galaxies fall too slowly (WGH1, MGP1) and companions are stripped (MBF). Nobody has shown that form B's action gives it.
2. **The lost energy.** A hot halo must give away its heat, 1e57, 6e58 and 5e59 erg for the three galaxies. That is about a tenth to a half of the energy of all their supernovae (one per 100 suns of stars, 1e51 erg each). The equation does not say where it goes.
3. **How much charge is held.** Any amount can rest on the law. The size of the halo (R_3) is still a rule.
4. **What turns free charge into held charge,** and why hot systems (clusters) are left out. Charge must be held before it gathers: a ready-made halo as dense in the middle as an ordinary one lies outside the equation.
5. **No new test.** In all that moves, these halos act much as ordinary ones do. That removes strains, and it also removes ways to tell the two apart.

So the holder has an equation now, and the open question has moved: from "what holds the halo" to "why has each halo a clock of its own, where does its heat go, and how is charge held before it is dense".

## Files

`syn25_shells.c`, `syn25_shells.py` (part 2), `syn25_gather.py` (reach), `syn25_start_d2.py` (second reading of start D), `syn25_drift.py` (part 3), `parts/` (all numbers), `lean/`, `repeat/`.

Mathematics used: alignment in flocks, joined to self-gravity by others before (Euler-Poisson-alignment): https://arxiv.org/abs/1411.1791, https://arxiv.org/abs/1702.08087, https://arxiv.org/abs/2111.11999. A cold rest state held by the action's own push together with such an alignment: not found in this repository and not found in two web searches; "not found" is not "new".

SYN25; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
