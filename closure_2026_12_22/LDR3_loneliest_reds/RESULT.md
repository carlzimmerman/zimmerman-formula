# LDR3 result: the loneliest red galaxies lean to one curve of the law, but do not decide

2026-12-22. Criteria 7c6a627261 (alone, first); addenda A1 (c14f098b7c, before the new companions were read), A2 to A4 (before the rest of the sky exists on disk); `DEPARTURES.md`. Information only: adopts nothing, moves no gate word. kappa = 1/2, 5.41 and L* are FITTED. Footings never pooled.

**In plain words.** A galaxy that obeys the law should need the same multiple of what it holds at every size. Ordinary halos need more and more as galaxies grow. We looked at red galaxies with nothing near their own size around them, and used the speeds of about 3,600 small companions that had not been read for this. Their pull hardly grows with size, as the law says. The simulated halos we had picked as rival fit badly. But other published halo recipes are flatter than that simulation, and against the flattest of them the law's lead is too small. **By the fair rule nobody can tell yet.**

## Words

| look | rule | canonical | alt |
|---|---|---|---|
| 1. B and C | frozen | **CANNOT TELL** (D = +6.2) [FRAGILE] | **CANNOT TELL** (+4.8) [FRAGILE] |
| 2. B, C and D | frozen, one simulation as rival | ONE CURVE OF THE LAW (+21.3) [FRAGILE] | ONE CURVE OF THE LAW (+20.7) [FRAGILE] |
| 2. the same data | A3, thirteen halo relations, level not trusted (post hoc for these data) | **CANNOT TELL** (smallest lead +3.7) | **CANNOT TELL** (+3.0) |
| independent program, 1 / 2 | frozen | CANNOT TELL (+8.7) / ONE CURVE (+10.8) | CANNOT TELL (+7.7) / ONE CURVE (+11.2) |

D = chi-square of halos less law; 9 is needed. **Cite the last line of our own three, not the second.** The second speaks against UniverseMachine's halos only.

## Numbers, canonical (alt: levels 0.86 times these, same slopes)

| sample | hosts / pairs | level at log star mass 11 | slope b | second program |
|---|---|---|---|---|
| B, DESI hosts without central speed | 1,497 / 2,000 | 0.74 | +0.36 +- 0.36 | 0.76, +0.51 +- 0.39 |
| C, SDSS outside DESI | 602 / 809 | 0.50 | +0.88 +- 0.80 | 0.52, +1.37 +- 0.68 |
| D, new faint companions | 639 / 777 | 0.76 | -0.63 +- 0.57 | 0.88, -0.46 +- 0.80 |
| B, C and D | | 0.69 | **+0.18 +- 0.28** | |
| A, where the lead came from | 1,740 / 2,365 | 0.77 | +0.02 +- 0.27 | 0.92, -0.11 +- 0.27 |
| the law on what a galaxy holds | | one level | 0 | |
| UniverseMachine's halos (0 / 0.1 dex more noise) | | 0.8 | +1.8 to +2.1 / +1.6 to +2.2 | +1.8 to +2.4 / +1.4 to +1.7 |
| thirteen halo relations | | 0.5 to 1.1 | +0.85 to +2.22 | |

Level 1 = weighed stars, 0.05 of companions, 0.9 star masses of gas. Stars alone are about 0.7.

## What speaks for the law
- The law fits better than each of the thirteen halo relations on both footings, by 9 or more against 11 (canonical) and 9 (alt) of them.
- The new companions, read once by a rule written before, gave the level of the old sample.
- Bent light round the same kind of galaxies gives level 0.71 and slope +0.36 +- 0.71 (lane LGL1): the same numbers, too weak to choose.

## What speaks against claiming it
1. **The rival was too steep.** `halo_line_check/`: UniverseMachine lies on the steep side of thirteen relations.
2. **That simulation has the wrong companions there.** With one mass cut on both sides it has about 1.6 times too many round lonely reds of every size, more than twice too many round the heaviest (second program: 0.42 +- 0.11 of the simulated number). Halos weighted to the real numbers give flatter lines (+0.2 to +1.3 here, +1.1 there).
3. **Without the lightest galaxies (10.3 to 10.6) the word goes** to CANNOT TELL, in both programs, with b = +0.83 +- 0.33.
4. **A looser lone rule (0.7 dex) gives NEITHER:** b = +0.85 +- 0.23. Company still breaks the law.
5. **A trend neither model predicts:** at equal star mass farther hosts need more than nearer ones, 0.33 +- 0.08 in ln per 0.05 in redshift (second program); ours shows it in A, B and D, not C. A third to a half of it is a drift of DESI's star masses with redshift (`ldr3_drift.out`, ADDENDUM_A4); the rest is open. Until it is understood no level here is safe.
6. **The level asks for almost no hot gas.** With 0.9 star masses of gas the law would sit at 1. Lane LGX1 looked in X-rays: about half the usual gas, 0.52 [0.09, 0.70] star masses, inside the room the law leaves on both footings (alt FRAGILE). That is a passed test, but 173 heavy galaxies carry it, and ordinary halos expect less gas round lonelier galaxies too.

## Star-mass noise, measured on the way (`ldr3_noise.out`)
DESI 0.120 +- 0.007 dex, Wisconsin 0.073 +- 0.013, GAMA 0.139 +- 0.007 for the same red galaxies. An error shared by all three would not show. FastSpecFit's masses are the DESI catalogue's own (they differ by 0.003 dex), so they are no third opinion.

## What would decide
The same faint companions on the rest of DESI's sky (E, about 3,300 pairs). Rule locked in A2 to A4. Forecast: if the law is true, 64 per cent of skies say so and 35 cannot tell; if ordinary halos are true, 92 to 99.8 per cent say so and none says the law.

## Limits
Hosts of A and B appear again in D with other companions. The chance of being lonely comes from one simulation. One survey dominates.

Termination line: LDR3; information only; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
