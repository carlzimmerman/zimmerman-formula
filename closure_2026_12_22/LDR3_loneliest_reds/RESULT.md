# LDR3 result: the loneliest red galaxies do not decide between the law and ordinary halos. Closed.

2026-12-22. Criteria 7c6a627261 (alone, first); addenda A1 (c14f098b7c, before the new companions were read), A2 to A4 (before the rest of the sky was on disk); `DEPARTURES.md`. Information only: adopts nothing, moves no gate word. kappa = 1/2, 5.41 and L* are FITTED. Footings never pooled.

**In plain words.** A galaxy that obeys the law should need the same multiple of what it holds at every size. Ordinary halos need more and more as galaxies grow. We looked at red galaxies with nothing near their own size around them and used the speeds of about 5,800 small companions that had not been read for this, over DESI's whole sky and part of SDSS's. Their need does not grow with size: the slope is 0.00 +- 0.23, and the law asks for 0. The steep halos of the usual simulations fit badly. But the flattest published halo recipes are not ruled out, and the independent program, on the same sky, does not find the law ahead of them. The rule written before asked both programs to agree. **They do not, so nobody can tell. This was the last look on these galaxies.**

## The final look: B, C, D and E

| program | canonical | alt |
|---|---|---|
| first | ONE CURVE OF THE LAW, smallest lead +10.9 [FRAGILE: 10 of 20 rows give CANNOT TELL] | CANNOT TELL, +8.7 |
| second, blind | CANNOT TELL, **-6.5** [with no hot gas and the level range kept: ORDINARY HALOS' LINE] | CANNOT TELL, **-6.7** [FRAGILE: each pair once gives ORDINARY HALOS' LINE] |
| **word (A3: both must agree)** | **CANNOT TELL** | **CANNOT TELL** |

The lead is chi-square of halos less law, against the best of thirteen halo relations (always Zhang+ 2022); 9 is needed. **Never cite the first program's word alone.**

| sample E, the rest of DESI's sky | hosts / pairs | level (canonical) | slope |
|---|---|---|---|
| first program | 1,915 / 2,223 | 0.61 (+- 0.13 in ln) | -0.38 +- 0.41 |
| second program | 1,564 / 1,860 | 0.91 (+- 0.11) | -0.70 +- 0.52 |
| all four samples, first / second | | 0.67 / 0.80 | 0.00 +- 0.23 / +0.09 +- 0.26 |

### Why the two programs differ
- **Which galaxies count as lonely** (`ldr3_cross.py`, post hoc). The pairs are the same, one by one. On the 1,331 hosts both programs keep, the first program's level is 1.06 +- 0.11, near the second's. On the 584 hosts only the first keeps (farther, z 0.135, and lighter), it is 0.30 +- 0.23. The first counts a host if DESI would have seen half of the galaxies ten times lighter at its distance, the second if it would have seen 90 per cent. So the first keeps hosts whose neighbours may have been missed. **With only the hosts both keep, the first program also says CANNOT TELL on both footings** (+7.8 / +8.0). Its word for the law rested on hosts whose loneliness is not sure.
- **Sample C.** It lies low and steep. The law has one level for all samples. In the second program's simulation C has a line of its own, and that is how the flat halos win there. Without C the law fits well and leads all thirteen, by 0.1 to 0.3 at least.

### What stands, by both programs
1. **The need of lonely red galaxies does not visibly grow with star mass from 10.3 to 11.8.** That is what the law says; it does not single out the law. The flattest halo relation with noise gives about +0.45 to +0.55.
2. **UniverseMachine, Simba, Wang+ 2021 and Zu & Mandelbaum are behind by 9 or more** (first +38 to +50, second +10 to +18). Without the lightest bin the second program loses that.
3. The trend with distance of the second look does not repeat in E (second program: +0.02 +- 0.14).

### Attacks on the first program's word (`ldr3_attack3.py`, post hoc)
| halos | smallest lead, canonical / alt |
|---|---|
| Zhang+ 2022, as judged | +10.7 / +8.6 |
| the same, as the program gives them back from invented skies (about 0.3 flatter in D and E) | **+3.6 / +1.4** |
| UniverseMachine's, weighed by the real number of companions | **+5.8 / +3.2** |
| E left out / B left out / D left out | +3.1, +12.3, +6.5 / +2.4, +9.0, +3.4 |

The level, 0.67 canonical and 0.65 (its lowest allowed value) alt, asks for almost no hot gas round these galaxies. With the measured gas of 0.45 it is 0.78 / 0.68.

### What this look could have said
Written before E was read: if the law is true, the first program names it in 70 per cent of skies and the second in 18; if halos are true, neither ever names the law. So a CANNOT TELL is a likely outcome in both worlds and speaks for neither.

## The earlier looks

| look | rule | canonical | alt |
|---|---|---|---|
| 1. B and C | frozen | **CANNOT TELL** (D = +6.2) [FRAGILE] | **CANNOT TELL** (+4.8) [FRAGILE] |
| 2. B, C and D | frozen, one simulation as rival | ONE CURVE OF THE LAW (+21.3) [FRAGILE] | ONE CURVE OF THE LAW (+20.7) [FRAGILE] |
| 2. the same data | A3, thirteen halo relations, level not trusted (post hoc for these data) | **CANNOT TELL** (smallest lead +3.7) | **CANNOT TELL** (+3.0) |
| independent program, 1 / 2 | frozen | CANNOT TELL (+8.7) / ONE CURVE (+10.8) | CANNOT TELL (+7.7) / ONE CURVE (+11.2) |

D = chi-square of halos less law; 9 is needed. The second line speaks against UniverseMachine's halos only.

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

## What spoke for the law after the second look
- The law fits better than each of the thirteen halo relations on both footings, by 9 or more against 11 (canonical) and 9 (alt) of them.
- The new companions, read once by a rule written before, gave the level of the old sample.
- Bent light round the same kind of galaxies gives level 0.71 and slope +0.36 +- 0.71 (lane LGL1): the same numbers, too weak to choose.

## What spoke against claiming it after the second look
1. **The rival was too steep.** `halo_line_check/`: UniverseMachine lies on the steep side of thirteen relations.
2. **That simulation has the wrong companions there.** With one mass cut on both sides it has about 1.6 times too many round lonely reds of every size, more than twice too many round the heaviest (second program: 0.42 +- 0.11 of the simulated number). Halos weighted to the real numbers give flatter lines (+0.2 to +1.3 here, +1.1 there).
3. **Without the lightest galaxies (10.3 to 10.6) the word goes** to CANNOT TELL, in both programs, with b = +0.83 +- 0.33.
4. **A looser lone rule (0.7 dex) gives NEITHER:** b = +0.85 +- 0.23. Company still breaks the law.
5. **A trend neither model predicts:** at equal star mass farther hosts need more than nearer ones, 0.33 +- 0.08 in ln per 0.05 in redshift (second program); ours shows it in A, B and D, not C. A third to a half of it is a drift of DESI's star masses with redshift (`ldr3_drift.out`, ADDENDUM_A4); the rest is open. Until it is understood no level here is safe.
6. **The level asks for almost no hot gas.** With 0.9 star masses of gas the law would sit at 1. Lane LGX1 looked in X-rays: about half the usual gas, 0.52 [0.09, 0.70] star masses, inside the room the law leaves on both footings (alt FRAGILE). That is a passed test, but 173 heavy galaxies carry it, and ordinary halos expect less gas round lonelier galaxies too.

## Star-mass noise, measured on the way (`ldr3_noise.out`)
DESI 0.120 +- 0.007 dex, Wisconsin 0.073 +- 0.013, GAMA 0.139 +- 0.007 for the same red galaxies. An error shared by all three would not show. FastSpecFit's masses are the DESI catalogue's own (they differ by 0.003 dex), so they are no third opinion.

## What would decide
Not more companions of these galaxies: both programs now lack a sharp rival, not speeds. Either a measured halo relation for lonely red galaxies alone, or sample C's hosts with DESI's star masses and depth. No further look is taken on these hosts.

## Limits
Hosts of A and B appear again in D with other companions. The chance of being lonely comes from one simulation. One survey dominates.

Termination line: LDR3; information only; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
