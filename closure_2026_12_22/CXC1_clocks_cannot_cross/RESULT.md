# CXC1 result: colliding clusters against one clock. SHUT as frozen, but a hostile review broke the measure: after the repairs CANNOT TELL here and WINDOW in the blind second program, whose milder word counts. The clean version is CXC2, SHUT in both programs for halos of 0.5 Mpc and more (corrected 2026-12-23: the smallest halo, 0.35 Mpc, gets through when seen from the side)

2026-12-22. Criteria 02ae6bb91c, committed alone; amendments A1 (a87af1e8f5), A2 (2bf90f0c3a), A3 (cb2f526854), A4 (8c460fcb99); hostile review in `review/`; proofs in `CXC1.lean` and `CXC1_JUMP.lean`; `DEPARTURES.md`. Designed after the first results of OFC1.
Information only: adopts nothing, moves no gate word. kappa = 1/2, 5.41 and L* are FITTED. Canonical and alt are graded apart, never pooled. Cold dark energy, never a particle.

## Answer

Form B's equation makes the cold halo out of one field, a clock. Such a halo is a fluid: at each place and time it has **one** velocity. When two of them meet, they press, brake and end as one lump in the middle. Real clusters do collide, and light bending shows the invisible mass **with the galaxies, not with the stopped gas.**

We let two clock halos collide in three dimensions and measured how far the lens peak lags behind its galaxies, divided by how far the gas lags: 0 is "went through", 1 is "stopped like the gas". Measured on seven halves of real clusters: 0.13 +- 0.08. Form B's clock gives 0.95 to 1.05.

**That looked decisive and was not.** The reviewer put heavy galaxies into the runs. A galaxy of 1.3e13 Msun makes a small lens peak of its own, and the measure then says "went through" (0.05), although most of the mass still sits in the middle. So the mass at the galaxies was compared with the mass at the gas as well.

## Words for form B's clock, n = 1 (the same on canonical and alt)

| | word | blind second program |
|---|---|---|
| as frozen: peaks alone, galaxies without mass | SHUT (0.95; with the law's pull 0.95 canonical, 0.96 alt) | SHUT (0.81) |
| peaks alone, galaxies up to 1.3e13 Msun | WINDOW (0.05) | WINDOW (0.01) |
| **A3: peaks and mass at one moment, galaxies up to 1.3e13** | **CANNOT TELL** (chi2 24.1; lines 28.7 and 11.8), FRAGILE | **WINDOW** (chi2 3.0) |
| the same with galaxies up to 3e12, six times the stars the Bullet has there (not a word fixed beforehand) | SHUT (39) | WINDOW (10.4) |
| **A4: the reviewer's own rule, mass read at the Bullet's distance of 721 kpc, galaxies up to 1.5e12** | **NOT EVALUABLE**: its control fails, 13.4 against a line of 11.8. All clock runs that get there read SHUT (99 or more) | not made |
| other shapes, as frozen | n = 0.5 and 1.5 SHUT; n = 3 NOT EVALUABLE; the family NOT EVALUABLE | n = 1 only |

**To the closing page goes WINDOW,** the milder of the two programs, as the criteria say. It changes nothing there: only SHUT would.

**Where the blind WINDOW comes from.** With galaxies of 3e12 or 1.3e13 Msun, every WINDOW moment of the blind program comes after the galaxies have fallen back and met a second time, 0.6 to 0.8 Gyr after their first passage; with 1.3e13 the misfit on the first way out is 58 or more. The Bullet is seen 0.1 to 0.2 Gyr after its first passage. The wide window lets a clock wait for a moment the Bullet is not in; CXC2 takes that away.

**Why the repairs did not settle it.** A3's three kindest runs carry a lump on each galaxy that one clock does not have, and two of them are read while the galaxies already fall back. A4's control fails because its halos have nearly stopped when they reach 721 kpc (549 km/s); started 1.3 or 1.6 times faster it passes with 0. The real Bullet moves apart at some 2,700 km/s. Both are faults of the scene, not of the clock. **`../CXC2_bullet_scene/` puts every run into the right scene, with the rule fixed first.**

**Why n = 3 has no reading.** Its halves collapse into one dense lump that holds the galaxies back: they come at most 439 kpc apart, also when started 1.3 or 1.6 times faster. At their largest distance these runs give 0.97 to 1.00. Nine of the faster repeats and the other checks of this shape were not made (`cxc1_grade.out`, "not run").

## What is proved (Lean, standard axioms, altered statements refused)

1. Two elements of one smooth flow never meet, in any number of dimensions; along the line through both centres their order never changes. Free galaxies do cross.
2. In a collision of two mirrored halves the plane in the middle is a wall for the clock.
3. **At a jump, the clock's own equation, its mass and its momentum cannot all be kept** (n = 1): together they allow no jump at all. Mass and momentum allow one; mass and the field allow another. So after the first shock the equation alone does not say what happens.

**Not proved:** that a clock keeps a smooth flow (at a shock it does not), and where the lens peaks end up.

## Limits

- **An assumption, said aloud:** the program keeps mass and momentum at shocks, because gravity needs momentum to be kept. With the other rule (`cxc1_slab.out`, one dimension only) the halves bounce and show weak bumps: the mass at the galaxies exceeds that in the middle by at most 0.1 to 0.3 of a halo's centre, where the Bullet needs about 0.6 to 0.9.
- **"b = 300, the kindest offset" in the frozen page was wrong.** Wider passages are kinder. At 1,000 kpc with heavy galaxies the clock even reads WINDOW. The Bullet's published models start 0 to 256 kpc apart.
- **Broad halos fail twice.** With R = 1 Mpc even halos of bodies that pass give 0.44 to 0.54.
- "Seven halves with published errors" was wrong for the Bullet: its error contains 0.15 of an earlier page's own. Without that part the mean is 0.089 +- 0.066.
- By the letter of amendment A1 the control of the frozen page would fail, because one of its three halo shapes (n = 3, R = 0.5) has no reading at any speed. Departure D7 counts the four that have one: 0.05, 0.24, 0.02, 0.13.
- **Second program** (`blind/`, particles instead of a grid, written from the criteria alone; it knew the f values quoted in A3): its words stand in the table. It made n = 1 only, so the other shapes rest on one program.

## Was it known?

In outline, yes. That a fluid-like dark halo would be stopped like the gas is in Markevitch et al. (2004). In this repository it stands since September (`merger_gate_supported_media_2026`: "no single-valued medium can pass through itself", with hand estimates); X32 left it UNDECIDED in October. A published view differs: Berezhiani and Khoury (2015) argue that superfluid halos can pass through each other below the speed of sound; the halves here meet far above it.

**Form B as adopted is not touched.** It puts the halos of hot systems in by hand (rule 5).

Termination line: CXC1; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
