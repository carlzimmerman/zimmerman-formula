# AFS2 result: NO POWER. The held-out systems cannot test where AFS1's layout laws act

> **POST HOC IN DESIGN.** These criteria were written after AFS1's real read had been seen. A formula that holds out
> is a description of these data, not a theory, and not a replacement of rules 5 and 6. The adopted rules change only
> by the owner's dated decision.
>
> G0, G1, G4, G5, G8, G9 and G14 are NOT COMPUTABLE FROM A FORMULA. kappa = 1/2 and 5.41 FITTED. Footings never
> pooled. Rule 6 and P9 stay ADOPTED. The registered DR4 wide-binary label is UNDECIDED on both footings. Adopts
> nothing.

**Files.** Criteria `FROZEN_CRITERIA.md` (4b5ca240db); departures `DEPARTURES.md` (D1, D2); checks `CHECKS.md`; the
read `HELDOUT_READ.md`, run once.

## 1. The incumbent checked against the record (CHECKS.md, DEPARTURES D2)

| class | the record's form-B (or law) value | AFS1's incumbent | outcome |
|---|---|---|---|
| SPARC | QX8 algebraic 0.054087 / 0.053718 | the same | reproduced. Not modelled here: the recorded G10a 0.0563 / 0.0558 also carries the exact-field correction and a per-galaxy Upsilon |
| LITTLE THINGS | RQ3 A9 median E -0.02515 / -0.06403 | -0.0252 / -0.0641 | reproduced (20 of the 26 galaxies) |
| dSph | X1 Delta[iso AQUAL L*0] (EFR1's R0) | median absolute difference 0.009 / 0.013 dex (mean difference +0.065) | reproduced, kept |
| KiDS | PD1 P2 mean sh -0.133 / -0.150, worst -0.635 / -0.675 | **-0.544 / -0.577, worst -1.41 / -1.45** | **NOT reproduced.** AFS1's D3 choice, KRR1's M3_formB at z = 0, is not the record's form B. PD1's kids(), run read-only on the same 59 points, reproduces the record exactly and replaces it |
| HUD | CDT1 R0 -0.647 / -0.686 | the same | reproduced |
| X-COP | RB1 KA-1 mean +0.0185 / +0.0096 (its own points) | +0.155 / +0.147 (BF1's x = 0.1-0.7 R500 points, M_sys at 0.7 R500) | **NOT reproduced; excluded** from the incumbent comparison |
| ellipticals | QX18 +0.210 / +0.189 | the same | reproduced |

**Correction to AFS1.** AFS1 said form B with rules 5 and 6 fits these seven classes worse than the bare law: held-out
0.2178 against 0.1737 / 0.1681. That came from its KiDS evaluation and **does not stand**. With the record's own KiDS
layout the incumbent's held-out loss is **0.1570 / 0.1564** over all seven classes, below the bare law. Over the six
classes left once X-COP is excluded it is 0.1710 / 0.1710.

## 2. The candidates (fixed by the frozen rule on search and validation only; `candidates.json`)

The rule took the lowest validation loss at complexity <= 9 / 15 / 25, plus the simplest entry within 5 % of the best,
per engine group and footing. A form had to appear on both footings. Six forms appeared on one footing only and were
excluded.

Each E multiplies the law: g = g_law(g_N) x 10^E, with sw(v) = 1/(1 + 10^-v). The leaves are:
- lm = log10((G M_b a0)^(1/4) / v*(0)), with v*(0) = 668.5 / 807.9 km/s;
- lrho = log10(mean enclosed baryon density / rho_DE).

| id | E | canonical | alt |
|---|---|---|---|
| C1 | c sw(lm lrho) | c = 0.506426 | c = 0.462506 |
| C2 | (1/2) sw(lm lrho) | (no constant) | (no constant) |
| C3 | sw(k lm^2) | k = -2.325216 | k = -2.158455 |

**What C1 and C2 do.** They boost gravity by up to 10^0.5 where lm x lrho > 0:
- hot systems, where the law speed exceeds v*: cluster cores, +0.32 to +0.42 dex;
- slow systems probed where the mean density falls below rho_DE: lensing outskirts, rising to +0.48 dex.

Dwarfs, spirals and ellipticals get +0 to +0.04 dex. This is a one-switch version of rules 5 and 6.

**What C3 does.** It peaks at +0.5 dex where the law speed is near v*: clusters +0.47, ellipticals +0.12 to +0.28,
massive spirals up to +0.3, lensing stacks +0.07 to +0.14, dwarfs 0.

## 3. Known answers and power (CHECKS.md, `power_scan.json`, DEPARTURES D1)

- **(a)** AFS1's held-out losses are reproduced: incumbent 0.2178 / 0.2178, bare law 0.1737 / 0.1681.
- **(b) FAILED at the frozen size.** The planted class-level law 0.2 sw(2 (lm + 1)), on synthetic held-out targets,
  is not detected. Its gain sits just under the within-class permutation null: 0.0109 against 0.0119 canonical, 0.0092
  against 0.0100 alt. The same law is detected at amplitudes 0.5 and 1.0.
  - So the test resolves a system-level law only when it moves the powered classes by about 0.22-0.24 dex rms or more.
  - D1 set the NO POWER line there (0.2405 / 0.2211 dex), before any candidate met a held-out target.
- **(c)** The noise twin does not hold out, as required.

## 4. The held-out test (HELDOUT_READ.md; per footing; powered classes SPARC 39, LT 5, dSph 23, HUD 27 held-out systems)

| | canonical: powered loss | canonical: D vs incumbent [2.5, 97.5 %] | canonical: separation | alt: powered loss | alt: D vs incumbent [2.5, 97.5 %] | alt: separation |
|---|---|---|---|---|---|---|
| incumbent | 0.2152 | | | 0.2170 | | |
| bare law | 0.2152 | | | 0.2170 | | |
| C1 | 0.2152 | +0.0000 [-0.0000, +0.0001] | 0.0011 | 0.2171 | +0.0000 [+0.0000, +0.0001] | 0.0007 |
| C2 | 0.2152 | +0.0000 [-0.0000, +0.0001] | 0.0011 | 0.2171 | +0.0000 [+0.0000, +0.0001] | 0.0008 |
| C3 | 0.2206 | **+0.0054 [+0.0027, +0.0088]** | 0.070 | 0.2218 | **+0.0047 [+0.0026, +0.0075]** | 0.058 |

- **Permutation nulls.** The 97.5 % gains lie within 0.0003 of zero for C1 and C2, and at -0.0029 / -0.0028 (within
  class) and +0.0075 / +0.0051 (across classes) for C3. No candidate reads PERM-PASS. The results against the bare law
  are identical, because on the powered classes the incumbent equals the law: rule 6 keeps the law there, and CDT1's
  R0 equals the law for the HUDs.
- **Per class, information.** Losses are canonical / alt. The NO POWER classes have one held-out system each.

  | class | C1 | C2 | C3 | incumbent | bare law |
  |---|---|---|---|---|---|
  | X-COP (1 cluster) | 0.042 / 0.061 | 0.043 / 0.051 | 0.011 / 0.007 | excluded | 0.309 / 0.273 |
  | KiDS (1 bin) | 0.036 / 0.042 | 0.035 / 0.047 | 0.031 / 0.025 | 0.152 / 0.148 | 0.032 / 0.026 |
  | ellipticals (1 galaxy) | 0.013 / 0.010 | 0.013 / 0.010 | 0.048 / 0.038 | 0.014 / 0.010 | 0.014 / 0.010 |

  C3 is worse on SPARC (0.048 / 0.047 against 0.032) and slightly worse on the HUDs. Over all seven classes C1-C3 read
  0.136-0.140, against the incumbent's 0.171 (X-COP excluded) and the bare law's 0.174 / 0.168. This rests on one
  cluster, one lensing bin and one elliptical.

## 5. Words

- **C1: NO POWER.** It differs from both comparators by 0.001 dex on the powered classes.
- **C2: NO POWER.** The same.
- **C3: NO POWER** by D1's line (separation 0.07 / 0.06). On the powered classes the bootstrap puts it worse than both
  the incumbent and the bare law, on both footings: D's 2.5 % bound is above zero, carried by the massive spirals. So
  C3 is NO POWER by the frozen word and a loss by the bootstrap.
- **Gate cards and RQ3:** not run. No candidate holds out.

**Lane word: NO POWER.**

AFS1's laws act on clusters, lensing outskirts and, for C3, ellipticals. AFS1's system split holds out one cluster,
one KiDS bin and one elliptical. On the classes with enough held-out systems the candidates equal the law, so the held
-out set cannot decide them. A verdict needs more held-out hot systems and lensing stacks, for example:
- X-COP plus the record's other cluster samples;
- per-lens KiDS stacks with their covariance;
- more ellipticals.

## 6. Departures and incidents

- **D1** (the NO POWER line, after known answer (b) failed) and **D2** (the incumbent as used) went in one commit,
  before any candidate met a held-out target.
- **Incident.** A path bug (AFS1's star import overwrote HERE) first wrote CHECKS.md, checks.json, candidates.json,
  power_scan.json and two work arrays into AFS1's folder as untracked files. They were deleted there and regenerated
  here, identical. AFS1's tracked files were not touched.

**Compute:** about 1 minute in one process; no search; no network.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
