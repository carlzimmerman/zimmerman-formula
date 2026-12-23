# CLF2 result: today, in galaxies alone, one stiffness cannot hold up form B's halos and leave discs straight

> **Second correction, 2026-12-22 (RGS1, `../RGS1_right_disc_sizes/RESULT.md`).** This page took the discs 1.4 to 1.8 times too large and allowed for no chance errors in masses and sizes. Both are put right in lane RGS1. Even for a galaxy held in place **the discs are silent** about the clock's stiffness, on both footings; this page said they rule out 0 to 6.3 per Mpc. With the right sizes alone they would rule out 0 to 1 (canonical) and 0 to 2 (alt). The ceiling of step 1 (3.52 / 3.35) uses no disc and stands.

> **Correction, 2026-12-22 (CLF4, `../CLF4_moving_galaxy/RESULT.md`).** The disc forecast here holds each galaxy in place ("The disc's answer is a snapshot", below). A galaxy that falls together with its halo stays nearly flat under the same equation.
> - **Withdrawn for free galaxies:** the word ONE STIFFNESS FAILS TODAY, every mu_K "the discs rule out", and the closing of CTS1's late window.
> - **Stands:** the ceiling (step 1): the action itself makes rule 6's halo only up to 3.52 (canonical) and 3.35 per Mpc (alt).
> - **New strain in its place:** with a soft clock, companions should fall too slowly. The main sample is 8.8 / 8.6 errors against mu_K = 0 and 5.1 / 4.9 against 3.5. The weakest sample, which decides by CLF4's rules, strains 0 (4.4 / 4.2) and allows 3.5. (Numbers corrected after MSS1; first published 7.7 / 7.5, 4.2 / 3.9, weakest sample allowing both.)
>
> The text below is unchanged.

2026-12-22. Criteria: `FROZEN_CRITERIA.md`, committed alone before any script (f54869b8dc). Departures: `DEPARTURES.md`. **Information only; adopts nothing; no gate word moves.** kappa = 1/2, 5.41 and L* FITTED. Footings never pooled. Cold dark energy, never a particle.

| | Canonical | Alt |
|---|---|---|
| **Word of the lane** | **ONE STIFFNESS FAILS TODAY** | **ONE STIFFNESS FAILS TODAY** |
| Largest mu_K with which the action itself makes rule 6's halo (U) | 3.52 per Mpc | 3.35 per Mpc |
| Every mu_K the discs rule out | 0 to 6.3 per Mpc | 0 to 6.3 per Mpc |
| First value on the grid they do not rule out (L) | 10 per Mpc (STRAINED) | 10 per Mpc (STRAINED) |

## In plain words

Form B's action has one number, mu_K, that says how stiffly its clock resists.
- **A halo needs the clock soft.** Only then does the action itself hold up the halo that gives the law. That works up to about 3.5 per Mpc.
- **Straight discs need it stiff.** With a soft clock, a neighbour's own cold dark energy props up the clock far outside the neighbour's halo. That pushes on the disc and bows it. 3,968 real discs show no bowing, which rules out every value up to 6.3 per Mpc.

The two demands do not meet, today, in the same galaxies. The record knew this gap from the early universe and from lensing (RPS1). Two things are new: it needs neither of them, and it does not need halos that reach far out. It appears even with halos that end exactly where rule 6 ends them.

**What it closes.** The record's list of ways out had one entry left: a stiffness that falls with cosmic time and settles between 0.91 and 1.00 (canonical) or 0.759 and 0.765 per Mpc (alt) today (CTS1). The discs rule those values out. Time alone cannot be the answer, because a halo and the space next to it share the same moment.

**What it leaves.** The stiffness has to depend on place: soft where the clock is held up, stiff where it falls. The adopted form B (mu_K = 1e9 per Mpc, halos by rules 4 and 6) already behaves like that, by rule and not from its action, and is untouched here.

This is not evidence for form B. Standard cosmology forecasts straight discs too.

## Step 1: the ceiling

Round halo, clock standing inside R_3, no charge outside. A larger mu_K adds pull, first at the edge.

| M_b (Msun) | R_3 | mu_K at which the pull at R_3 is 5 / 10 / 20 per cent above the law, canonical | alt |
|---|---|---|---|
| 1e9 | 24.5 kpc | 4.39 / 6.24 / 8.85 | 4.19 / 5.95 / 8.43 |
| **1e10 (votes)** | 52.7 kpc | 2.47 / **3.52** / 5.00 | 2.35 / **3.35** / 4.77 |
| 1e11 | 113.5 kpc | 1.39 / 1.98 / 2.82 | 1.32 / 1.89 / 2.69 |

Two methods agree to 0.01 per Mpc (shooting, `clf2_ceiling.out`; Newton's method on a grid, `clf2_grid.out`).

## Steps 2 and 3: the discs

A = 1 would be the bend that form B's static equation gives for the field at that mu_K; 0 is no bend. 0.55 stands for a full signal with masses and distances wrong by the factor 1.8. Thickness 0.1; "margin" is the smallest (0.55 - A)/error over both cuts and all thicknesses.

| mu_K per Mpc | A, canonical (cut i / ii) | Margin | Word | A, alt (cut i / ii) | Margin | Word |
|---|---|---|---|---|---|---|
| 0 | -0.07 +- 0.06 / -0.03 +- 0.08 | 6.9 | RULED OUT | -0.07 +- 0.06 / -0.04 +- 0.08 | 7.6 | RULED OUT |
| 1 | -0.05 +- 0.07 / -0.03 +- 0.08 | 7.0 | RULED OUT | -0.05 +- 0.06 / -0.03 +- 0.08 | 6.8 | RULED OUT |
| 2 | -0.03 +- 0.07 / -0.03 +- 0.09 | 6.8 | RULED OUT | -0.05 +- 0.07 / -0.04 +- 0.08 | 7.1 | RULED OUT |
| 4 | -0.05 +- 0.07 / -0.04 +- 0.10 | 5.8 | RULED OUT | -0.05 +- 0.07 / -0.04 +- 0.10 | 5.9 | RULED OUT |
| 6.3 | -0.04 +- 0.09 / -0.05 +- 0.11 | 5.5 | RULED OUT | -0.04 +- 0.09 / -0.05 +- 0.11 | 5.4 | RULED OUT |
| 10 | -0.03 +- 0.14 / -0.12 +- 0.15 | 4.3 | STRAINED | -0.04 +- 0.13 / -0.12 +- 0.14 | 4.5 | STRAINED |
| 16 | -0.13 +- 0.16 / -0.16 +- 0.16 | 4.2 | STRAINED | -0.13 +- 0.15 / -0.19 +- 0.15 | 4.5 | STRAINED |
| 25, 40 | | | NO POWER | | | NO POWER |

- **Known signal.** 0.55 planted at mu_K = 2, 800 times over both footings, both cuts and two thicknesses: never as low as the data, which lie 7 to 12 scatters below.
- **Second program** (SYN16's blind author's draws and fit, tail written again): RULED OUT at 0, 2 and 6.3 on both footings, by 7.0 to 12 errors.
- **How weak would the neighbours have to be?** At 95 per cent the discs allow at most about a fifth of the forecast (0.11/0.55 at mu_K = 2). Neighbours would have to hold less than about a fifth of the cold dark energy that the law needs.
- **Halos ending at 1.5 R_3** (information): RULED OUT at every mu_K from 0 to 16 on both footings; at 25 and 40 STRAINED (canonical) and RULED OUT (alt).
- **The disc's own edge.** If a disc's own standing region ends at 10 disc lengths instead of 150, it bends 15 to 18 per cent more, so the forecast used here is on the low side (`clf2_edge_bend.out`).

**Where the power sits** (after the fact, does not vote). Pairs and groups carry it. Lone discs cannot tell, and without the strongest tenth of the forecasts the test is weak. Discs that never lie inside a neighbour's halo rule out mu_K = 0 and 2 on their own (margins 6.1 and 5.4 canonical, 6.8 and 5.8 alt). About 800 discs count.

## What this changes in the record

- **CTS1** (clock-time stiffness): its late window, 0.912 to 1.00 / 0.759 to 0.765 per Mpc, is ruled out by the discs, under the limits below. It was the one entry still open on the one-stiffness list (`../../closure_2026_12_10/DJN1_dynamic_join/JOIN_VERDICT.md`).
- **KR2**: the rotation-curve row allowed 0.1 to 6.31 per Mpc today (canonical). The discs rule out all of it.
- **RPS1**: "one number, two jobs" no longer rests on the early universe.

## What is not shown

- **The disc's answer is a snapshot.** It is the static one of SYN15, in every row. The MBF lanes find no steady state for a body moving through a held clock at mu_K = 0. If its halo drained instead of bowing its disc, form B would lose its law there: also a failure, not the one measured here.
- **Stiffness that depends on place** is not tested. The record tried keys on expansion (TK1), acceleration (AKD1, KYN1) and tides (TDK1). Each had to bridge the whole gap from the early universe, at least 8.9e6 per Mpc, down to a halo. The discs ask for far less: from about 3.5 to somewhere above 6.3.
- Why a halo ends at R_3 (HRE1: such an edge is not a static solution of the action). It is put in here, as in rule 6.
- Neighbours are the survey's galaxies. Cold dark energy between galaxies and the halos of groups as wholes are left out; both would add to the push.

## Expected, written before

U between 2 and 8 (0.85): yes. RULED OUT at mu_K = 0 (0.4) and ONE STIFFNESS FAILS TODAY (0.3): both came out, neither was the likely one.

## Checks

- With the tail switched off the program returns CLF1's fits exactly. The linear tail holds to 10 per cent up to 16 per Mpc (`clf2_tail.out`, `clf2_grid.out`); it fails that line at 25 and 40, which do not vote.
- Mocks passed for every row before its fit was opened. Turned by 90 degrees and handed to the wrong disc: nothing, in every row.
- MUTATE (A = 1 planted): RULED OUT becomes NO POWER at mu_K = 0 on both footings, exit 1.
- Lean, `CLF2.lean`: 12 theorems, exit 0, standard axioms only; all 12 statements of the false twin fail.

Termination line: CLF2; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
