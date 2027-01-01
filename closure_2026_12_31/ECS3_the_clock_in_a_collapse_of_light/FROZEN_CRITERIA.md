# ECS3 frozen criteria: does the even clock behave in a collapse of light as it does in a collapse of cold matter?

2026-12-31. Written before any program of this lane; time and sha256 in FREEZE_STAMP.txt. **Information only; adopts nothing; moves no gate word.** kappa = 1/2 and 5.41 are FITTED; no footing enters. No data are read.

## 1. Why

ECS1 found for round clouds of cold matter: even slices reach a visible singular point p at a finite time of the far clock; after that a whole range of slices hangs on p, and one passes p without pull; that one has the largest volume and is also the limit of a small smooth core. Six papers of 30 December 2026 ("Vacuum gravitational collapse" I to VI) claim that gravity waves alone can make such a point. Paper III shows that a round gas of light is a uniform limit of pure gravity-wave solutions, and builds a round, self-similar one. **So a round gas of light is the nearest case that can be computed in one dimension. It is a stand-in. It is not their vacuum solution, and nothing found here is a finding about that solution.**

## 2. What is computed

Units G = c = 1, M = total mass seen from far. Slices: K = 0, far clock N = 1 at infinity, D^2 N = N [K_ij K^ij + 4 pi (E + S)], and S = E for light. The push and the helper are left out, as in ECS1.

**Case A, one stream (Paper III, Theorem 9.4).** Massless particles with the single self-similar energy e = sqrt 3 fall in, turn at a shrinking radius around a flat ball, and go out again. One number: the amount of gas, or, equivalently, the frequency shift kappa_0 on the last light cone that closes on p (1 = no gas, 0 = most gas). Main value 0.5; also 0.9, 0.2, 0.05, 0.01. After p: empty flat space (nothing new comes out of p).
**Case B, two streams with equal shifts (Paper III, Theorem 9.3, the "matched sphere").** A second stream falls in through the first light cone of p. Shifts kappa_0 = chi: main 0.5; also 0.9, 0.2, 0.05, 0.01. Both energies sqrt 3, so the whole is its own mirror image in time. After p: the mirror image, with a smooth centre again.
**Case C, light falling straight in (Vaidya, m = lambda v).** A textbook case, and the limit that Paper III uses for its second stream. lambda = 1/32 main, also 1/20. After p: the line r = 0 is singular.

The paper's bands of small but finite width are replaced by single energies. One check with a band of width 0.1.

**The cut.** In A all particles whose scale is larger than b_0 are left out. Outside p's past light cone only the outgoing stream is left; its shells do not cross and have no radial pressure, so each keeps its mass, and the outermost one joins to Schwarzschild without a layer. In B both streams are cut so that the two outermost shells cross at the mirror moment; outside one of them a single stream is left, outside both it is Schwarzschild. In C the light stops at v = v_0. Slices that start before the outermost shell has met p's past light cone are not needed and not computed.

## 3. What I know or found by hand before writing this. Not blind

1. ECS1's page, result and second report, and a reading report on the six papers (its sections 2.3, 3.2, 4.6). ECS2, if it exists, was not opened.
2. In a self-similar massless gas an even cone through p obeys k + 6P = 3 (the paper's symbols), and along the paper's radial coordinate (k + 6P - 3)' = 3 mu - 2, with mu = 2m/r. At p's past cone the left side minus 3 is positive, at p's first light cone negative. So whenever light leaves p there is an even cone through p with mu below 2/3.
3. The clock on such a cone goes as r^s with s(s + 1) = (mu + 2k^2)/(1 - mu + k^2) for light, and (mu/2 + 4k^2)/(1 - mu + k^2) for cold matter. For light s < 1 exactly when mu < 2/3, and then slices from a smooth centre are drawn to the cone, with (own time left at the centre) ~ (far time left)^(1/(1-s)). So I expect a finite meeting.
4. Case A outside p's past cone has a closed form: each shell moves as light with one impact parameter in the field of its own fixed mass.
5. Case C: light leaves p for lambda up to 1/16 (known); even cones exist up to lambda = 1/6, with mu = (2/3)(1 - sqrt(1 - 6 lambda)) at the meeting. So there p is met but dark for lambda from 1/16 to 1/6.
6. How many slices can hang on p should depend on how many light rays leave p. In A and B only one does.

None of this was checked with numbers before this page was written.

## 4. Known answers, before anything else. If one is missed, no word

- K1. Flat space: slices hung on a point, T = 1.8540747 sqrt(C), to 1e-6.
- K2. Hole: last slice at r = 3/2, C = 3 sqrt3/4, rate falling by e in 1.8371, each to 1e-3.
- K3. Cold clouds of ECS1, my own program: met at T = 328.138928773 (n = 3, b = 100) and 290.992618193 (n = 2, b = 100), to 1e-6.
- K4. Cold cloud n = 3: clock at the centre falls as (time left)^0.06640 (b = 100) and ^0.00517 (b = 1000); slices and formula, each within 1 per cent.
- K5. No gas: p's past cone at y = -2, first light cone at y = 0, shift 1, to 1e-8.
- K6. Vaidya: two straight rays for lambda below 1/16, at v/r = (1 -+ sqrt(1 - 16 lambda))/(4 lambda), from my own ray program, to 1e-6.

## 5. Claims and lines

- **L1, rebuilt.** Einstein's equations hold to 1e-5 of their largest term at every tested place (a place closer than 1e-3 to the sheet where the gas turns is left out), by a program that sees only the metric and traces the particles itself. The end is visible from far for every amount of gas from 0 up to a largest one, a*; its value is printed.
- **L2, met.** In A (all five), B (all five) and C (both): even slices from the smooth centre reach p at a finite far clock time. Two ways agree on C at the edge to 1e-5 of itself (or 1e-5 in units M^2) for three slices each in the three main cases.
- **L3, the power.** The measured fall of the centre's rate, taken from the slices alone (dt_c/dT), has the power s of the formula within 1 per cent, in all cases of L2. Smallest and largest depth are printed.
- **L4, passing.** At each tried time after the meeting (0.01 to 100 M) there is one slice with no pull, and it joins on: its C tends to the C of the meeting.
- **L5, hanging.** The slices that hang on p are counted at one fixed time by a scan over C. Expected: one in A and B, a whole range in C. No vote.
- **L6, largest.** At every tried time the slice without pull has more volume than every hung one, two ways (volumes summed; 4 pi times the time integral of the difference in C) within 1e-3 of the difference. In C the volume falls all along the range. A climb in volume from five rough starts ends on the slice without pull.
- **L7, smooth core.** A: the shells smaller than eps are left out, so there is no singular point at all. C: the first light, up to v = eps, is replaced by one thin heavy shell, so that no light leaves the end. As eps falls, C of the one slice goes to C of the slice without pull: at the smallest eps the gap is below 1e-3 of the distance to the hung slice. B: only if time allows; if not, said so.
- **L8, trapped later.** A and C, with a heavy shell of light falling in later so that p's light never gets out: the difference in C between the slice without pull and the hung ones falls below 1e-3 M^2 within 30 M after the trapping. No vote; the size outside the hole is printed.

**Two ways.** First: the slice followed as a differential equation. Second: volume made stationary on a mesh by Newton's method, no equation followed.

**Sabotage, each must be seen.** S1: the matter term in the slice's equation halved; the two ways must part by more than 1e-3. S2: the gas pressure S left out of the clock's equation; the clock from it must miss dt_c/dT by more than 1 per cent, and the power by more than 5 per cent. S3: the angular pressure of the gas halved in L1; the residual must pass 1e-2.

## 6. Words

- **THE SAME:** L1, L2, L4, L6 and L7 hold. Meaning: what ECS1 found for cold matter (finite meeting, one largest slice, the smooth-core limit) holds in this stand-in too.
- **NOT THE SAME:** one of L2, L4, L6, L7 fails in a case whose p is visible from far. The claim and the case are named.
- **CANNOT TELL:** a known answer is missed, a sabotage is not seen, L1 fails, or the two ways disagree and the reason is not found.
- For the formula alone: **THE POWER HOLDS** if K4 and L3 hold, **THE POWER FAILS** if not.

What a good word does not mean: nothing about the vacuum solution itself, nothing about what comes out of p, nothing about collapses that are not round. It adopts no line. The largest slice after p needs the space beyond p to be given first, and that is a choice in all three cases.

## 7. Expected, written now

L1 0.93. L2: A 0.97, B 0.92, C 0.97. L3 0.95. L4 0.93. L5: one in A 0.93, one in B 0.85, a range in C 0.95. L6 0.95. L7: A 0.93, C 0.95. L8 0.9. THE SAME 0.8. THE POWER HOLDS 0.93.

Weakest: case B with small shifts. If its depth at the mirror moment passes 2/3, the even cone there no longer draws slices in; then there are three even cones, and the largest slice could rest on p for a finite time.

Termination line: ECS3; information only; adopts nothing; moves no gate word.
