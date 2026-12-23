# TCL1 result: can the threshold clock hold a galaxy cluster? A settled halo cannot, by about nine errors. A halo whose matter never settles might, just: CANNOT TELL

2026-12-23. Criteria 4571fd13f5, committed alone; addendum A1 (a halo that lasts) ad27f16cc3, committed alone after the main number was seen; `DEPARTURES.md`. **Information only: adopts nothing, moves no gate word.** kappa = 1/2, 5.41 and L* are FITTED. Canonical and alt are graded apart, never pooled. Cold dark energy, never a particle.

## In plain words

- **This clock has a ceiling.** However hard it pushes, its flux never passes a0. So the cold mass inside a radius r always stays below a0 r^2/G. No history and no slow loss of energy changes that. Proved in Lean.
- **Real clusters stand above the ceiling in their middle:** 26 of 28 at 100 kpc. On canonical they hold 1.7 times the ceiling by gas pressure (12 clusters) and 3.2 times by bent light (16 clusters); on alt 1.4 and 2.7. But each way of weighing may be off by a quarter of the cold mass. That leaves 4.8 errors on canonical and 3.7 on alt, under the line of 5.
- **A halo that has settled may hold much less:** what form B's law gives at rest. Clusters hold about five times that. **9.4 errors on canonical, 8.7 on alt: SHUT on both.**
- **What is left:** cold matter that never settles. It would have to keep falling in from beyond R500 and going out again, in nearly every cluster, and even then stand at the ceiling.
- **For one equation for all halos this means:** the threshold clock may do for galaxies. In clusters it needs help, unless their cold matter never comes to rest.

## The words

| question | | canonical | alt |
|---|---|---|---|
| **Frozen: can any state of this clock hold the cores?** | main program | **CANNOT TELL**, 4.80, FRAGILE | **CANNOT TELL**, 3.72, FRAGILE |
| | blind program | CANNOT TELL, 4.81, FRAGILE | CANNOT TELL, 3.73, FRAGILE |
| **A1: can a settled halo?** | main program | **SHUT**, 9.41 | **SHUT**, 8.71, FRAGILE |
| | blind program | SHUT, 9.37, FRAGILE | SHUT, 8.69, FRAGILE |

Settled means at rest, turning, or with equal motion in all directions and pressure that falls outward. The milder word of the two programs counts, so A1 is FRAGILE on both: at 50 kpc only 8 of 12 X-COP clusters stand clear of their own errors, where 9 are asked for (C there 7.0 to 7.8).

## The numbers at 100 kpc

K is the cold mass over the ceiling. K_law is what the law gives at rest round the same gas and stars. Errors contain a common 0.2 of the total mass for each way of weighing.

| | ln K canonical | ln K alt | over the law, canonical | over the law, alt |
|---|---|---|---|---|
| X-COP, gas pressure, 12 | 0.52 +- 0.24 (1.7 times) | 0.33 +- 0.24 (1.4) | 4.2 times (5.8 errors) | 3.7 times (5.4) |
| CLASH, bent light, 16 | 1.17 +- 0.25 (3.2) | 0.98 +- 0.25 (2.7) | 6.4 times (7.5) | 5.7 times (7.0) |

Mean K of X-COP by radius, canonical / alt: 2.3 / 1.9 at 50 kpc, 1.9 / 1.5 at 100, 1.6 / 1.3 at 200, 1.4 / 1.2 at 300, 1.1 / 0.9 at 500, 0.6 / 0.5 at 1000. CLASH: 3.5 / 2.9, 3.3 / 2.7, 2.7 / 2.2 at 200, 1.7 / 1.4 at 400.

**What turns the main word.** Canonical: the seven clusters with measured stars alone give SHUT (5.6); the law's extra pull counted on top of all matter gives WINDOW (2.1). Alt: to WINDOW go masses 20 per cent lower (2.1), a common error of 0.3 (2.6), one error shared by both ways (2.7), the law on top (1.2), and in the blind program stars twice as heavy (2.2). Two clusters lie below the ceiling, A1644 and A2255. Both have no measured stars and borrow the heaviest profile of the others.

## Why a loss of energy does not help

A loss makes cold matter settle. Settled matter holds K_law at most. So a time tau short enough to make galaxies' halos settle also empties the clusters, unless fresh matter keeps falling in. How far that reaches needs runs of a growing cluster; none were made here.

## A hole in the equation, found by the blind program

A thin cold sheet of mass a0 r^2/G reaches the ceiling with finite energy: at 100 kpc it needs a fall of 413 km/s (canonical) or 454 (alt), at 10 kpc 131 or 144 (checked by formula, `tcl1_extras.out`). There the push is infinite and past it the equation has no answer. For matter that sticks into sheets the rule is therefore not complete. This is a fault of the equation, not a way out for clusters.

## Beside, no vote

- **The Bullet's two halves** as lane CXC2 builds them stand at 3.7 and 2.4 times the ceiling (canonical, near 330 kpc; alt 3.1 and 2.0). So a test of a slow loss that starts from those halos (HEQ5, side B) starts from halos this clock cannot hold.
- **Galaxies respect the ceiling:** in SPARC the largest cold pull is 0.51 / 0.42 of a0 in the middle galaxy; above 1 by three errors stand 6 of 175 on canonical and 1 on alt (blind).
- A core at K = 0.9 is pushed out with 7 a0 and doubles its radius in 0.1 to 0.2 Gyr.

## What it does and does not say

- It holds for every clock whose cold part is carried by form B's push alone: OPR11's threshold clock, FCP1's fixed cost inside its zone, form B's own clock without stiffness. It does not hold with a stiffness (OFC1, OFC2, KWH1).
- **Form B as adopted is not touched.** Its rule 5 puts the halos of clusters in by hand.
- Not new: that the law's extra pull never passes a0 (MAS1; outside, Brada and Milgrom 1999), and that the law gives too little in cluster cores (OFC1, CKP1; outside, since the 1990s). New here: the ceiling for any state of this clock, the bound for settled halos with any motion inside, and the count for both.

## Checks

- Lean (`TCL1.lean`, `TCL1_A1.lean`): 10 and 9 statements, standard axioms only; seven altered ones proved false.
- Known answers: a made-up cluster gives K by program and by formula alike; the clusters' own gas and stars with the law's halo stay below 0.87 of the ceiling; halos planted on the law read zero. Sabotage refused, exit 1.
- **Blind program** (`blind/`), from the frozen pages alone with its own loaders: C agrees to 0.04 everywhere it counts. It found the fault in A1's wording for streams (`DEPARTURES.md`, D3).

## Against this result

1. The common error of 0.2 decides the main word. More clusters would not help; better weighing would.
2. The two ways differ by 0.65 in ln K. CLASH's clusters are heavier, but the two were never put on the same clusters here.
3. The ceiling hangs on form B's push at strong field, E/(1 + E), where galaxies test it least. A small extra term that grows with E would lift it.

Files: `tcl1_real.out`, `tcl1_a1.out`, `tcl1_extras.out`, `tcl1_check.out`, `tcl1_a1_check.out`, `*_MUTATE.out`, `compile*.txt`, `blind/`.

Termination line: TCL1; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
