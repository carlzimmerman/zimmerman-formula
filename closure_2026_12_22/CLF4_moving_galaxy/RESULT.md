# CLF4 result: a galaxy that is free to fall with its halo hardly bends, so straight discs do not rule out form B's equation. The price: it should fall too slowly

2026-12-22. Criteria: `FROZEN_CRITERIA.md`, committed alone before any script (2a62d030ce); addenda A1 to A3, each committed alone (c7cf590d90, 58736e8feb, 9e400aa03b). Departures: `DEPARTURES.md`. **Information only; adopts nothing; no gate word moves.** kappa = 1/2, 5.41 and L* FITTED. Footings never pooled. Cold dark energy, never a particle.

> **Correction, 2026-12-22, part B only.** Part B takes LVM1's data, and those had two faults, found by MSS1 (`../MSS1_one_mass_scale/RESULT.md`): star masses on two scales, and too few random points. `clf4_fall.py` was run again unedited on the repaired data, by MSS1 and once more here, with the same output byte for byte. **At mu_K 0 the word goes from ALLOWED to STRAINED on both footings** (weakest sample 4.4 and 4.2 errors, was 2.7 and 2.5). At 2 and 3.5 it stays ALLOWED, nothing reaches RULED OUT, L_fall stays 0, so the lane word REOPENED stands. The numbers below are the corrected ones; the old ones are in `clf4_fall.out`, the new in `corrected/`. Parts A and C do not use these data. The catalogue's red/blue label is on two scales as well and is not repaired, so these numbers may still move a little.

> **Second correction, 2026-12-22, part B only.** MSS2 (`../MSS2_all_repairs/RESULT.md`, `repaired/clf4_fall.out`) repaired the red/blue label, the rule for "lone" and the law's average as well, and ran `clf4_fall.py` again with that average put in. With the whole halo falling slowly, weakest sample, canonical / alt: mu_K 0: 4.7 / 4.6 errors, STRAINED. **mu_K 2: 3.3 / 3.1, now STRAINED (was ALLOWED).** mu_K 3.5: 2.5 / 2.3, ALLOWED. L_fall stays 0 and the lane word REOPENED stands. These numbers replace the ones of section B, which are left as they were. One caution: LVM1's joined number mixes red (0.80 +- 0.11) and blue (1.50 +- 0.25) galaxies, 2.6 errors apart, so a word built on it is softer than its error says.

## In plain words

Form B's equation, solved with everything held still, says a neighbour's pull should bow a disc. 3,968 real discs are not bowed (SYN15). CLF1 and CLF2, the two earlier lanes of this series, used that forecast to rule things out.

**That forecast holds the galaxy in place, as if nailed down.** A real galaxy falls, and its cold dark energy falls with it. Solved that way, the same equation says:
- **Once galaxy and halo fall together, the disc is flat.** Exactly, if all its stars lie inside the halo.
- **While the push is still growing, the disc bends the other way**, and less: by about half of the nailed-down answer if the push grows over a billion years, a fifth over two billion (extended disc of 1e10 Msun).

So straight discs are what the equation gives for most galaxies, and **the discs cannot tell**. The words that CLF1 and CLF2 drew from them are withdrawn.

**The price.** The push does not vanish, it slows the fall. A galaxy with a halo m times its ordinary mass falls at only 1/(1 + m) of the pull inside a bigger galaxy's halo. In real companions m is about 2.6, so they would fall at about 0.3 of it. Companions of lone galaxies seem to fall as fast as light says they should. On the main sample even the mildest version (m = 1) is 8.8 errors off for the softest clock. The weakest sample has it 4.4 errors off (alt 4.2), and by the rules set beforehand the weakest sample counts; the line for ruled out is 5. **So this is strained, not ruled out.**

This solves nothing yet, and it is not evidence for form B: standard cosmology also forecasts straight discs, and companions that fall as light says.

| | Canonical | Alt |
|---|---|---|
| A. Do the discs rule out a soft clock for free galaxies? | **THE DISCS CANNOT TELL** | **THE DISCS CANNOT TELL** |
| B. Fall of companions at mu_K 0, 2, 3.5 per Mpc (weakest sample votes; second correction) | **STRAINED**, **STRAINED**, ALLOWED | **STRAINED**, **STRAINED**, ALLOWED |
| B on the main sample alone (does not vote; second correction) | RULED OUT, RULED OUT, STRAINED | RULED OUT, RULED OUT, STRAINED |
| C. Do companions keep their halos? | YES (29 galaxies) | same (no a0 in it) |
| **Lane word** | **REOPENED** | **REOPENED** |

I had expected NO SOFT CLOCK (0.65). It did not come out.

## The equation for a free galaxy

First order in the push p, halo ending at rule 6's R_3. Bend as a share of the nailed-down one (thickness 0.2, 1e10 Msun, canonical, mu_K 0; minus = the other way). q = G M_b/(a0 R_d^2) is small for extended discs.

| Push grows over | q 0.27 | q 0.81 | q 2.47 |
|---|---|---|---|
| 0.5 Gyr | -0.78 | -0.31 | -0.09 |
| 1 Gyr | -0.43 | -0.14 | -0.04 |
| 2 Gyr | -0.18 | -0.05 | -0.014 |
| settled | -0.035 | -0.0003 | 0.0000 |

- **What is left when settled** comes only from stars beyond the halo's edge. For the most spread-out heavy discs (q 0.27, 1e11 Msun) that is not small: -0.25.
- **Why the rest goes flat.** Settled means the halo's charge feels no force beyond the common fall. Then the clock field and the pull inside are the same field with one free size, of one sign everywhere, and that size must be zero because the stars feel no net force.
- **Fall of the whole:** a = g - p M_tau/(M_b + M_tau). Program and formula agree to 1e-4.
- **Blind reader** (`blind/`, given the equations only, two methods of its own): all 18 rows agree, by 0.0006 of p or better in 17 and 0.008 in one (line: 0.05).
- **Strong pushes** (full nonlinear program, at the push that carries the weight, 0.014 / 0.0125 a0): the bend is 0.72 to 0.95 of the simple one at 0.5 Gyr and 0.62 to 0.92 at 1 Gyr. At 2 Gyr the simple answer is not reliable: charge streams cross.

## A. The discs

Strength A: 1 = the bend a free galaxy would show, 0 = none; thickness 0.1, cut (i) / (ii).

| Push grows over | mu_K | Canonical | Reading | Alt | Reading |
|---|---|---|---|---|---|
| nailed down | 0 | -0.06 +- 0.05 / -0.03 +- 0.07 | RULED OUT | -0.06 +- 0.05 / -0.04 +- 0.07 | RULED OUT |
| 0.25 Gyr | 0 | +0.03 +- 0.05 / -0.01 +- 0.08 | RULED OUT | +0.03 +- 0.05 / +0.00 +- 0.07 | RULED OUT |
| 0.5 Gyr | 0 | +0.02 +- 0.06 / -0.05 +- 0.11 | RULED OUT | +0.02 +- 0.06 / -0.02 +- 0.09 | RULED OUT |
| 0.5 Gyr | 3.5 | -0.00 +- 0.08 / -0.03 +- 0.13 | STRAINED | +0.02 +- 0.07 / -0.02 +- 0.12 | STRAINED |
| 1 Gyr | 0 | -0.00 +- 0.10 / -0.12 +- 0.19 | NO POWER | +0.01 +- 0.10 / -0.08 +- 0.17 | NO POWER |
| 2 Gyr | 0 | -0.06 +- 0.20 / -0.44 +- 0.48 | NO POWER | -0.04 +- 0.19 / -0.27 +- 0.38 | NO POWER |

- **By the letter** the word is CANNOT TELL already because test signals came back 10 to 25 per cent too strong in four voting cells (A1). The readings above ignore that, which is the harsh choice here, and end at the same word. The 1 Gyr row includes the factor 0.62 from the strong pushes.
- **Longest growth time ruled out at all three mu_K: 0.25 Gyr**, on both footings.
- **No free time scale (A3, after the fact).** For a push that falls as 1/d^2 and motions in random directions, each neighbour acts like a push growing over sqrt(d/2a). For most of the push that is 10 billion years or more. The discs then have NO POWER at mu_K 0, 2, 3.5 and 6.3, on both footings. The kindest case would need A = 1; measured at mu_K 0: 0.08 +- 0.18 canonical, 0.14 +- 0.18 alt.

## B. The fall of companions

LVM1's lensing and speeds of the companions of lone galaxies, with one change: the companion feels less than light does. L = measured light over the light that the speeds call for; 1 = as light says. Each companion's halo adds only its own ordinary mass again (m = 1).

| mu_K per Mpc | Canonical, main | Weakest sample | Alt, main | Weakest sample |
|---|---|---|---|---|
| no push | 0.88 +- 0.12 (1.0 errors) | 1.07 +- 0.20 | 0.89 +- 0.12 (0.9) | 1.09 +- 0.21 |
| 0 | 0.46 +- 0.06 (8.8) | 0.55 +- 0.10 (4.4) | 0.46 +- 0.06 (8.6) | 0.56 +- 0.11 (4.2) |
| 2 | 0.54 +- 0.07 (6.4) | 0.65 +- 0.12 (2.9) | 0.55 +- 0.07 (6.2) | 0.66 +- 0.13 (2.7) |
| 3.5 | 0.59 +- 0.08 (5.1) | 0.71 +- 0.14 (2.1) | 0.60 +- 0.08 (4.9) | 0.73 +- 0.14 (1.9) |
| 6.3 | 0.66 +- 0.09 (3.7) | 0.80 +- 0.15 (1.3) | 0.68 +- 0.09 (3.5) | 0.82 +- 0.16 (1.1) |
| 10 | 0.71 +- 0.10 (3.0) | 0.86 +- 0.16 (0.8) | 0.73 +- 0.10 (2.7) | 0.88 +- 0.17 (0.7) |

- **The weakest sample** is "hosts with a companion". Before the correction it started at 1.35 with no push at all, 1.5 errors high, and that kept the slow fall allowed. It now starts at 1.07 and no longer disagrees with the main sample. Every other sample is 7.4 to 11.6 errors off at mu_K 0.
- **A companion that holds all the halo it can** (reported, no vote): RULED OUT at mu_K 0 on every sample, both footings (7.8 and 8.2 errors at the weakest).
- **Push outside the host's halo only:** main sample 4.8 (canonical) and 4.9 errors (alt) at mu_K 0, 2.8 at 3.5; weakest sample 1.9 at 0. Nothing is ruled out, so L_fall = 0.
- **A way out, not tested:** if a companion did not carry its halo along but had it remade out of the host's as it moves, it would fall at the full pull. The MBF lanes found no steady state of that kind at mu_K 0.

**C.** 29 SPARC galaxies lie within 300 kpc of a much brighter one. Median m 2.61; 93 per cent are above 1.

## What this changes in the record

- **CLF1, parts B and C:** "the clock falls" and "k_max = 2" rested on the nailed-down forecast. **Withdrawn for free galaxies.** Its theorem (part A) stands.
- **CLF2:** ONE STIFFNESS FAILS TODAY is **withdrawn**. Its ceiling stands: the action makes rule 6's halo only up to 3.52 (canonical) and 3.35 per Mpc (alt). The discs no longer give a floor.
- **CTS1's late window** (0.912 to 1.00 and 0.759 to 0.765 per Mpc), which CLF2 called shut, is **not shut by the discs**. The main companion sample is 6 to 9 errors against it, the weakest 2.7 to 4.4 (it lies between the rows for 0 and 2).
- **SYN15's own number stands:** the static field is ruled out. What falls is the step from there to real galaxies. Its page belongs to another session and is not edited.
- **Adopted form B** (P9, halos by rules 4 and 6) is untouched: there neither the bend nor the slow fall arises.

## What is not shown

- That any one action does the whole job. Why a halo ends at R_3 is still put in by hand.
- **Pushes that swing back and forth.** The blind reader notes that an orbiting neighbour turns the sign round again and can hit the halo's own rhythm (0.1 to 8 Gyr). Only growing pushes are tested.
- **Strong pushes.** Above about 0.01 to 0.02 a0 a slowly pushed halo starts to lose its edge.
- Discs are thin sheets in the bend, round bodies in the halo's answer.
- Pairs of large galaxies, such as the Milky Way and Andromeda: a soft clock would slow their approach too. Not computed here; done afterwards in LGF1 (`../LGF1_slow_fall_local_group/RESULT.md`): it cannot tell. Many lone pairs followed in MGP1 (`../MGP1_many_galaxy_pairs/RESULT.md`): on alt, clocks no stiffer than 0.5 per Mpc are ruled out there by a narrow margin; on canonical they are strained, on the line (corrected 2026-12-22 for the catalogue's sky area; it said "strained, not ruled out, and not firmly").

## Checks

- Nailed-down stars feel exactly g; the static answer returns SYN15's; half the step changes nothing; settled galaxies show no push.
- Check (b), against MBF11's stored runs, **fails as worded** (0.71 against a line of 0.1). It agrees to 0.04 for the first 6 time units. Later the stored runs are smoothed by their grid (D2).
- With no push LVM1's star masses come back to 0.0003. Forecasts turned by 90 degrees give nothing.
- Sabotage: the push on the charge turned round fails check (b) from the first line; a planted full signal turns RULED OUT into NO POWER on both footings. Step B's sabotage did not change its word on the first data (D4), because that word was already the kindest one. On the corrected data it does: STRAINED becomes ALLOWED at mu_K 0 on both footings (`corrected/clf4_fall_MUTATE.out`).
- Calibration, cut (i) only: 0.55 planted 100 times at 0.5 Gyr (mu_K 0) and at 0.25 Gyr (mu_K 3.5) never comes back as low as the real discs, which lie 7.2 to 10.2 scatters below.
- Lean, `CLF4.lean`: 14 theorems, exit 0, standard axioms only; all 14 false versions fail.

CLF4; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
