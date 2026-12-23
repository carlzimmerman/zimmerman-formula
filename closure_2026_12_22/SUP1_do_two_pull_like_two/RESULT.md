# SUP1 RESULT: do two galaxies side by side pull as much as the two added up?

2026-12-22. Criteria 46dd81fda5 (alone, first); programs, checks and amendment A1 ba55f6348f (before the pair's lensing was read); addendum A2 7c9240bb13 (alone, before any number on corrected masses); `DEPARTURES.md`. Information only: adopts nothing, moves no gate word. kappa = 1/2, 5.41 and L* are FITTED. Footings never pooled.

**In plain words.** If the extra pull comes from stuff, two galaxies must bend light as much as the first plus the second. If it comes from a square-root law of the ordinary matter, a pair must fall short of the sum by about a quarter. 2,399 lone pairs of equal-size galaxies do not fall short. They read 1.17 +- 0.17 of the sum. That leans against the law, by 2.3 errors, and is what stuff would do. It is a lean, not a verdict.

> **Correction, 22 December 2026 (found while preparing [SUP2](../SUP2_pairs_on_new_sky/ADDENDUM_A2.md)).** The forecast 0.77 lets the law's halo run on to all radii. Form B as adopted does not: by its rule 6 the law's halo ends at 81 to 110 kpc for these galaxies, and nearly all rings used here lie outside. **So this page judges the law without an edge, not form B as adopted.** Form B asks for 1 if each galaxy keeps its own edge, and for at least 0.79 to 0.83 if a pair counts as one system. The numbers and words below stand for the law without an edge.
>
> **Second correction, same day ([SUP2 addendum A4](../SUP2_pairs_on_new_sky/ADDENDUM_A4.md)).** The forecast 0.77 also treats each pair as alone in the universe. In a law of this kind the pull of everything outside makes pulls add. The single galaxies of this page fall off too fast for a law without outside pull (chi-square 34 / 35 for 4) and fit one of about 0.04 a0, which asks a pair for **0.92**, hardly less than halos (0.96). **So this page judges only a law with neither an edge nor an outside pull.** It says nothing against a law with an outside pull of that size.

**Corrected the same day.** The first version read 1.29 +- 0.23 from one draw of single galaxies, on star masses that the DESI catalogue gives on two scales (lane MSS1 found it). Below, all masses are on one scale and five draws are pooled. The word did not change on either footing.

| | canonical | alt |
|---|---|---|
| **Frozen word** | **LEANS TO ADDING UP** [FRAGILE] | **LEANS TO ADDING UP** [FRAGILE] |
| Q measured | 1.174 +- 0.174 | the same |
| law's forecast | 0.769 | 0.768 |
| simulated universe (halos added up) | 0.957 +- 0.004 | the same |

**FRAGILE:** 8 of the 11 stress rows read CANNOT TELL, 3 keep the word, none leans the other way. Every row lies above the law's forecast (1.02 to 1.34); they share data, so this is not eleven votes. Lowest: sources behind z + 0.3, 1.02 +- 0.15, 1.6 errors above the law.

**What the correction did** (`sup1_a2.py`, `corrected/`)

| | one draw | five draws pooled | scatter of one draw |
|---|---|---|---|
| masses as published | 1.290 +- 0.228 (first version) | 1.249 +- 0.186 | 0.050 |
| masses on one scale | 1.181 +- 0.178 | **1.174 +- 0.174** | 0.071 |

- Control: old masses and old seeds give the first version back line by line.
- The flag of the heavy scale sits on 2.3 per cent of the pair members and 1.7 per cent of the singles, because these galaxies are far away. The bias in star mass is 0.001 dex.
- Q fell by 0.075, more than the 0.05 expected in A2, and not in the direction that bias would push it (up). 2,375 pairs are in both lists and their own signal moved by 1 per cent; the sum of the singles rose by 5, though 98 per cent of the single galaxies are the same (`sup1_a2_why.py`). So this is mostly the luck of which singles are drawn, about 0.04 on a difference of two pooled values, 1.9 times that here. It is not cleanly separated from the masses.
- Pairs and singles with DESI redshifts only, free of the mass and the label fault but short of crowded places (no vote): 1.22 +- 0.20.
- Not repaired: the red/blue label, wrong for about 0.3 per cent of the members.

**Second program** (own shear estimator, own random points, bootstrap over pairs instead of sky patches; written by the same author after the first number was read, so not blind), now on the mass correction of MSS1's blind program: Q = 1.21, 68 per cent 0.99 to 1.43, 95 per cent 0.82 to 1.70; 1.8 per cent of the draws lie below 0.77. First version: 1.34 and 0.3 per cent. It uses four singles per member, so its own draw noise is larger.

| ring, kpc | 100-160 | 160-250 | 250-400 | 400-630 | 630-1000 |
|---|---|---|---|---|---|
| pair, Msun/pc^2 | 21.8 +- 6.9 | 25.3 +- 6.9 | 12.1 +- 2.8 | 8.0 +- 2.5 | 3.7 +- 1.6 |
| sum of two singles | 20.5 +- 1.4 | 20.9 +- 1.4 | 12.5 +- 1.0 | 6.4 +- 1.1 | 2.5 +- 0.5 |

## What it means
- **It touches laws that read the whole field of ordinary matter at once and run on without an edge.** It does not judge form B as adopted, nor a law with an outside pull of about 0.04 a0 (see the two corrections at the top). Seen from outside, such a law cannot tell two galaxies from one of twice the mass.
- **It does not touch a law that acts once per galaxy** (SYN20's "once per peak"): that adds up by construction. If the lean holds, this is the kind of law that is left. Not computed: balls round centres (BRC).
- **It does not favour the law over dark matter.** Ordinary halos forecast 0.96, 1.3 errors below the reading.
- The signature that dark matter cannot fake, Q well below 1, is not seen.

## Limits
- The two forecasts are only 0.2 apart. To tell them apart at 3 errors the error must fall to about 0.063, a factor 2.8, or about 8 times the data. To exclude the law at 3 errors, if the value stays where it is, 0.135 is enough: about 1.7 times the data.
- The first version's unclean check (one half of the singles over the other, 0.752 +- 0.104, 2.4 errors off) is replaced by one with no galaxy in both halves: 1.103 +- 0.140, 0.7 errors off, PASS. Checks (a) and (c) pass on the pooled sums.
- The error of 0.174 is a jackknife over sky patches for these five draws; other draws add about 0.03.
- Rings beyond 400 kpc carry 69 per cent of the weight; within 400 kpc Q = 1.08 +- 0.19, 1.5 errors from the law.
- The law's forecast gives pairs and singles the same gas per star. Shared hot gas round pairs would raise it. Singles with a partner too faint for DESI lower Q by at most about 0.03.
- Shear is not corrected for calibrated source redshifts; that cancels in Q.

## Not new
That halos do not add up in MOND is known theory (Bilek, arXiv:2408.02725), a review names pairs as a test (arXiv:2612.15663), and pairs have been lensed before (arXiv:1811.04940). In one web search we found no measurement of this ratio; that is not a claim that none exists.

**Files.** `sup1_catalog.py`, `sup1_law.py`, `sup1_sim.py`, `sup1_shear.py`, `sup1_grade.py` (checks, real), `sup1_second.py`, their outputs (first version: `sup1_real.out`, `sup1_second.out`); `ADDENDUM_A2.md`, `sup1_a2.py`, `sup1_a2_why.py`, `corrected/` (what counts now: `new_pooled_real.out`). Tables outside git: `_external_data/sup1/`, `_external_data/sup1_a2/`.

Termination line: SUP1; information only; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
