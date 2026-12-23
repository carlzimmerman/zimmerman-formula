# ACW1: can any cold component save the web's lensing when the law reads ordinary matter only?

2026-12-22. **The word of the frozen criteria is EXCLUDED on canonical and on alt** (d664e1c100, fixed before any program; +174.7 / +229.4 where 9 excludes).
**Read it with two conditions.** No layout of a cold component within the fair share hides this law from cosmic shear *if* the clumping of the universe has the size the oldest light asks for, *and* ordinary matter lies about where these boxes put it. A cold component laid out at will can hide the law if either condition is dropped: if shear is read with the clumping left free, or, at or near the line, if all ordinary matter is smeared over about 1 Mpc. So we call it **EXCLUDED [FRAGILE]**. The checker (`REVIEW_1.md`) found the second reading; the first version of this page said "not fragile".
The word is about one law, TTG1's, fed by ALL ordinary matter. It is no word on form B, whose law is of another kind.

## What we asked

Let ordinary matter and light feel Newton's pull of everything plus the law's extra pull, read from ordinary matter alone. TTG1 worked this out for one cold component, and cosmic shear excluded it. Would another do better? We did not guess its physics. We used two things true of all of them: its density is never below zero, and its total is at most the fair share (5.41 times ordinary matter). Then we looked for the layout that hides the law best, afresh in every box and at every distance. No real cold component could follow such a plan.

## What came out

Misfit to the KiDS-Legacy shear data beyond Newton's web (9 or more excludes):

| | canonical | alt |
|---|---|---|
| TTG1's own cold component (its record) | +458 | +502 |
| **the graded reading: best of three fixed ways to weigh the scales** | **+174.7** | **+229.4** |
| the same: clumping free / wide ranges / no alignment / large scales only | +78.6 / +169.7 / +179.0 / +57.5 | +94.7 / +222.9 / +234.2 / +86.1 |
| the same: first / second set of random numbers; matter smeared over 1 Mpc | +134.2 / +298.6; +103.6 | +184.4 / +358.0; +155.6 |

A kinder search, beside the criteria: the shear data themselves choose the layout, and the cold may also hold each scale above or below Newton's power. Newton's web gets the same freedom.

| layout chosen by the shear data | canonical | alt |
|---|---|---|
| both boxes, real data | +82.2 (checker +65) | +113.6 |
| first box, data without noise | +51.4 (checker +56) | +93.8 |
| first box, real data | +42.0 (checker +30) | +67.7 |
| the cold stops pulling on ordinary matter at redshift 2; no noise | +67.5 | +102.9 |
| **ordinary matter smeared over 1 Mpc**, no noise | **+6.2** (checker +10) | +16.9 |
| the same, real data | +2.2 (checker -20) | +5.8 |
| **clumping left free**, no noise | **+0.1** (checker +0.6) | **+0.6** |

Light's power over Newton's with the best layout (flat weights, ordinary matter as in Newton's web, canonical):

| wave number k, per Mpc | 0.1 | 0.3 | 0.6 | 1 | 2 |
|---|---|---|---|---|---|
| z 0.25 | 1.00 | 1.71 | 4.93 | 4.38 | 2.92 |
| z 0.5 | 1.00 | 1.00 | 2.27 | 3.91 | 3.25 |

- **On large scales a cold component CAN hide the law.** In the 250 Mpc boxes at z 0.5 and 1 nothing, or almost nothing, is left over. The class map (`../TTG1N_written_theory_note/CLASS_MAP.md`) said, without a calculation, that no choice of cold component cures the shear. For the large scales that was wrong. The answer comes from a few Mpc and below, and from the last few billion years.
- **Why it fails there:** the law's lensing sits in lumps round ordinary matter. A density that is never negative can only fill the gaps between lumps, and it runs out before they are full.
- **A cold that leaves ordinary matter less clumped does not get away.** If its pull stops at redshift 2, the law still pulls ordinary matter together (0.6 to 1.2 of its usual power at k above 0.5, z 0.5 and 0.25), and the misfit does not shrink.
- **Twice the cold barely helps. Half the extra pull could be hidden** (small boxes at z 0.5, the only ones tried; checker: at 0.75 of the pull a fifth is left over, at 0.6 nothing). So the word rests on the law's full strength in the web.
- **The best layouts are like nothing known.** Nearly all the cold (0.98 to 0.99) sits where ordinary matter is thin, packed into about 1 per cent of the volume, and none of it in galaxies.

**The crack that stays open.** Gas would have to be blown about 1 Mpc out of every galaxy and group, and the cold would have to avoid galaxies in just the right way at every time. With stars and cold gas left in place (8 per cent) and only the gas smeared, the checker finds +11 at 1 Mpc and +36 at 0.5 Mpc (canonical). We know of no cause for such a cold, and groups and clusters are measured to hold cold mass. That is a reason to think the crack leads nowhere, not a proof.

**Law fed by settled matter only (word B, rough): CONSISTENT** on both footings (+0.0 / -1.5), for a cold laid out at will. With lumps like real ones SLQ1 (`../SLQ1_settled_law_thin_halo`) closes that branch, because shear and the light round lone galaxies cannot be met together.

## Checks

TTG1's own web came back (ln R within 0.07). Without the law nothing is left over (J 0.0000). The search meets exact water filling to 0.03 per cent, and every bound is within 4 per cent of the layout found (line 10). OVL1's known shear answer came back (+169.9). With a cold density allowed below zero the word turns to CONSISTENT and the program exits 1, as it must. The bound itself is checked in Lean (`lean/ACW1.lean`, five statements on the three standard axioms; a false twin fails).

The checker, with own programs: the formula is right; the extra pull agrees to 1.7 per cent in power at z 0.5; the least power is not beaten (J 0.889 against 0.899, bound 0.876); the graded shear numbers come back (+180). It disagreed with our reading, and we took its reading over.

## What is weak

- The size of the misfit is not known to better than a factor of two. The second small box has too little clumping (0.62 of what is expected, checker), which makes the law look worse. The first is close to typical.
- The kinder search gives the best layout found, not a proven least.
- Only one smearing length was run here, a plain blur of all ordinary matter, and the fit adds hot-gas feedback on top, so the gas is partly counted twice (kind).
- One law, one range. A law that reaches less far, or pulls less in the web, is not covered.
- Shear only. The oldest light, galaxies and clusters were not read.

Departures: `DEPARTURES.md` (fifteen).

Information only; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
