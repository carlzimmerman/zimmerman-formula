# KWH1: the clock that is soft where it is held, with its whole halo, is no longer shut by lone galaxies. ONLY STRAINED.

2026-12-22. Criteria frozen in f74a9e5985. Information only; adopts nothing; moves no gate word. kappa = 1/2, 5.41 and L* are FITTED. Footings never pooled. **First program only: the blind second program is still being written, and the milder word counts.**

| | canonical | alt |
|---|---|---|
| **Galaxies: light and lone pairs** | **ONLY STRAINED, FRAGILE** (3.36 errors) | **ONLY STRAINED** (4.09 errors) |
| **With clusters, one clock for all** | **SHUT, FRAGILE** (5.35 errors) | **SHUT, FRAGILE [ROTATION CURVES AGAINST]** (5.61 errors) |
| Best setting for galaxies | 5 per Mpc, theta 0.5 | 5 per Mpc, theta 0.5 |
| there: light / pairs / clusters | 0.0 / 3.4 / 4.2 | 2.0 / 3.6 / 4.1 |
| there: SPARC galaxies measured beyond the core (line 5 per cent) | 2.0 per cent | 2.0 per cent |

## In plain words

- **The old verdict came from where the halo was cut.** CLF5 found that this clock's halo bends far too little light (5.7 errors at 6.3 per Mpc, more above). That halo stopped where the stiffness sets in. The same equations also let charge rest further out: a core that keeps the law, an empty gap, and a shell of charge around it.
- **With the shell, light stops objecting** at 3.5 and 5 per Mpc: 0.0 to 2.0 errors at theta 0.5, by each setting's kindest row.
- **Now lone pairs object.** All that charge has to be pushed along when two galaxies fall towards each other, so they fall too slowly: 3.4 and 3.6 errors at 5 per Mpc, about 4.1 to 4.4 at 3.5. This objection is not firm: see test 2 below.
- **Rotation curves do not object** at the best setting. The shell squeezes the core, but only 2 per cent of the SPARC galaxies are measured beyond it. Inside the core the pull is the law's to better than 5 per cent (`kwh1_inside.out`).
- **Clusters want about 6 to 8 per Mpc and never fit well:** 3.5 errors at best. One clock for galaxies and clusters stays shut, by a small margin.

This is not evidence for form B. Ordinary halos fit the same light as well or better.

## Joint count for galaxies (light with pairs, in errors), theta 0.5

| mu per Mpc | 2 | 3.5 | 5 | 6.3 | 8 | 10 | 16 |
|---|---|---|---|---|---|---|---|
| canonical: light | 1.4 | 0.0 | 0.0 | 3.0 | 3.8 | 4.2 | 5.0 |
| canonical: pairs | 5.1 | 4.1 | 3.4 | 2.8 | 2.4 | 1.9 | 1.4 |
| **canonical: together** | 5.2 | 4.1 | **3.4** | 4.1 | 4.5 | 4.7 | 5.1 |
| alt: light | 1.8 | 0.0 | 2.0 | 3.6 | 3.5 | 4.2 | 5.2 |
| alt: pairs | 5.2 | 4.3 | 3.6 | 3.0 | 2.4 | 2.1 | 1.5 |
| **alt: together** | 5.5 | 4.3 | **4.1** | 4.7 | 4.3 | 4.7 | 5.4 |
| clusters, canonical / alt | 8.8 / 8.7 | 5.9 / 5.8 | 4.2 / 4.1 | 3.6 / 3.5 | 4.0 / 3.6 | 5.2 / 4.8 | 9.1 / 8.5 |

Theta 0.8 and 0.95 do worse: 4.1 / 4.4 and 4.2 / 4.4 at best. All rows: `kwh1_joint.out`.

## What it hangs on

- **The rows named beforehand.** With the push cut by (1 + mu d) exp(-mu d), canonical turns to OPEN AGAIN (2.65); alt stays (3.46). With 0.3 for the clusters' common error, "everything" turns to STRAINED on both (4.4 / 4.9). Theta 0.8 only and X up to 60 turn nothing.
- **The kindest row.** The frozen rule takes the kindest of CLF5's seven rows for each setting. Each row alone gives the same word: 3.4 to 4.4 (canonical), 4.1 to 4.97 (alt). On alt the main row alone is a hair under the line of 5 (`kwh1_after.out`, no vote).
- **How good the fits are.** Main row, chi-square for 44 rings: ordinary halos 48.7; this halo 57.0 / 60.8 at 5 per Mpc and 52.8 / 58.7 at 3.5; its core alone 113 to 175 at 6.3 to 16 (CLF5).
- **What the galaxies must be.** At the best setting ordinary matter is 1.7 to 3.0 times the catalogue's stars, at the top of its range in one mass bin. The resting charge is 6 to 17 times the ordinary matter; the cosmic share is 5.41.
- **The dip.** In the gap the pull falls to 0.4 to 0.6 of the law's, between about 40 and 100 kpc, for the lightest (canonical) and the heaviest bin (both).

## After the words, without a vote: five tests of this result

**1. It is the shell that light likes, not the softer clock** (`kwh1_one_piece.out`). The same fit with halos in one piece only, kindest row, canonical / alt:

| | 3.5 per Mpc | 5 per Mpc |
|---|---|---|
| one piece, theta 0.5 / 0.8 / 0.95 (canonical) | 5.1 / 4.8 / 4.7 | 5.9 / 5.3 / 5.1 |
| the same (alt) | 5.1 / 4.8 / 4.6 | 6.0 / 5.3 / 5.1 |
| with the shell, theta 0.5 | 0.0 / 0.0 | 0.0 / 2.0 |

Both the whole halo and ordinary halos have 9 free numbers in this fit. The choice of theta is not charged for.

**2. The lone pairs' objection hangs on what a pair is made of** (`kwh1_pairs_own.out`). The frozen count pushes all the charge of the simulated halos, at the weight WGH1 measured. The halos fitted here hold less: at 5 per Mpc 0.6 to 0.8 of the simulated weight. So there are two other ways to count, one on each side. Best together with light, canonical / alt:
- each galaxy pushes only its own halo's charge, the rest of the measured weight falls freely: **1.9 / 2.2, OPEN AGAIN**;
- frozen count: 3.4 / 4.1, ONLY STRAINED;
- the pairs weigh only what their own halos hold: **4.9 / 5.5, STRAINED / SHUT**.

The word stays the frozen one. Nobody has shown whether such free charge exists beside a resting halo. OPR8 found the same hinge on its own (its weak point 1): if only the held charge pushes, pairs allow every stiffness from 2 up.

**3. The core keeps its charge, if it is a little smaller** (`kwh1_edge.out`). In the gap the clock's push and the pull nearly balance. A core that fills the whole soft zone sits on the edge: in the heaviest bin slipped charge would be driven out to the shell. A core that ends at 0.8 of the soft zone holds: slipped charge falls back, and it carries the same shell. It is about 15 to 20 per cent smaller. Then 5 to 6 per cent of the SPARC galaxies are measured beyond it at 5 per Mpc, on the line, and about 1 at 3.5 (`kwh1_price.out`). Only slow slipping of single bits of charge was tested, not the whole halo's swings.

**4. Inside the core the pull stays the law's** (`kwh1_inside.out`), to better than 5 per cent. Charge further out makes the core smaller, not weaker.

**5. Galaxy groups object to the best setting** (`kwh1_groups.out`, OPR7's group gate unchanged, 20 groups). With charge at rest wherever a group can hold it, the clock pulls about 3.2 to 3.6 times too hard at 5 per Mpc and 1.4 to 2 times too hard at 3.5. The groups' mean is met only from 2.1 to 3.2 per Mpc, both footings and all theta together. There the galaxies' own word is strained or worse. A group that holds less charge than it can would escape this; nothing in the equations says it does.

## Not counted here

- **Groups** have no vote in the frozen criteria: see test 5 above.
- **How such a halo forms.** Nothing says how a core, a gap and a shell would come to rest. CLF6 finds that streams that pass through each other do not form even the core.
- Whether the whole halo is stable against swinging; more than one shell; the early universe (CTS1's history is assumed); neighbours' depth.
- The clock pushes a little harder inside the gap than assumed. Leaving that out is mild.

## Checks

- (a) Extra pull at theta 0: 3.518, 3.354, 1.979, 1.888 against 3.52, 3.35, 1.98, 1.89. (b) CLF3's edges: 53.1, 80.6, 60.0 against 53.1, 80.5, 60.0 kpc. (c) CLF5's scores come back to 0.02. (d) The static equations hold to 0.54 per cent; no negative charge. (e) A planted halo, wrong footing and three times too heavy, turns ALLOWED to RULED OUT at the setting the real light likes best (27 / 25 errors), exit 1.
- Clusters: at theta 0 the reading is OFC2's to 0.006; a planted halo of the term reads 0 (0.005 at most).
- Pairs: WGH1's stored widths come back exactly; the push without an edge is CLF5's.
- Failed on the way and repaired, all in `DEPARTURES.md`: check (d) with too coarse rows; the first form of the sabotage, which could not turn the word; the first form of one pair check.

## Order of work

The programs were committed after the first cluster numbers and before any light or pair number. An early draft of the solver went in under the criteria's message by mistake; the criteria did not change.

Expected, written before: galaxies OPEN AGAIN 0.4, ONLY STRAINED 0.35, STAYS SHUT 0.25; everything SHUT 0.45; rotation curves against 0.5.

Termination line: KWH1; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
