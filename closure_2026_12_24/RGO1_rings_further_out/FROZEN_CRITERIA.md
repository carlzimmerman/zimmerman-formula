# RGO1 rules: at equal ordinary pull, do rings further out turn slower than the law, in every kind of disc?

Written 2026-12-24, before any speed of this lane was set beside the law. TEST lane, follow-up of [EQP1](../EQP1_rings_at_equal_pull/RESULT.md). Information only; adopts nothing; no gate word moves. kappa = 1/2, 5.41 and L* are FITTED. Canonical and alt are never pooled.

## Why
EQP1 found, after its word and among about ten descriptions tried, that at equal ordinary pull rings further out are slow by -0.161 (canonical) / -0.165 (alt) dex of speed per factor ten in ring over disc length, in gas-poor and gas-rich discs alike. A pattern found that way has to repeat on discs it was not found in, with rules saved first.

## Not blind, and how fresh the discs are
The old discs' answer is known from EQP1. The **new** discs were never read for this pattern, nor for the gas-share trend: earlier lanes left them out for tilt, low mass, few rings inside, or being edge-on. Some were seen by other lanes at their last ring or in the usual galaxy law plot. No speed of a new disc was set beside the law while writing this.

## Discs (`rgo1_store.py`; on disk already, no download)
283 old (119 SPARC, 132 Apertif, 32 WALLABY) and 160 new (42, 94, 24). Main cut: tilt 30 degrees or more, not interacting. Rings from one disc length and, in Apertif and WALLABY, from one beam outward. A disc needs rings in two or more steps of 0.2 dex in pull. That leaves 82 new and 240 old.

## Number (`rgo1.py`)
miss = own free level of each disc + one free curve in ordinary pull for all + mass term + **d** x log10(ring over disc length). Speeds against the law as a formula, ring by ring. A disc far beyond chance counts less. Error: discs drawn again 400 times.

## Lines, from 160 made-up skies per truth (`rgo1_rules.out`)
Every sky carries wrong star and gas masses, distances, star sizes, star weights drifting outward, tilts, slow warps, blurred inner rings, own wiggles and speed errors.
- **Law line:** 2.33 spreads below the mean of the kindest of four law truths: the formula, the full field equation, the law beside a steady pull of neighbours (0.05 a0), any kinked curve in pull. NEW: -0.129 / -0.127.
- **Repeat line:** 1.96 spreads above the mean of skies with EQP1's slope planted. NEW: -0.095 / -0.105.
- **Halo range:** 95 per cent range of two ordinary halo recipes (Moster, Behroozi) with their scatter.

## Words
**1. The new discs alone.** REPEATS: at or below both lines. REPEATS, WEAKER: below the law line only. DOES NOT REPEAT: above both. CANNOT TELL: between. (Planted skies are told REPEATS in 84 / 90 per cent; law skies in 0 to 2; halo skies in about 40, CANNOT TELL in 24 to 41.)

**2. Suspects, on all discs.** Each asks whether d stays at or below the law line: rings within 1.5 beams out; last ring out; full field equation in place of the formula; stars lighter outward by 0.1 dex per factor ten; gas 0.15 dex heavier; stars 0.15 dex heavier; star discs measured on images only; SPARC alone; Apertif and WALLABY alone; tilt 45 to 75; above 10^9.5; beyond two disc lengths. A row whose law line EQP1's own slope would pass in fewer than 8 skies of 10 is shown and has no vote (known already: Apertif and WALLABY alone; beyond two disc lengths).

**3. Size, on all discs.** STEEPER THAN, AS, or LESS THAN HALOS MAKE IT.

**Lane word.**
- NOT SHOWN: the new discs say DOES NOT REPEAT on either footing, or three or more voting suspects take it away on either.
- CANNOT TELL: else, if the new discs say CANNOT TELL on either footing.
- HOLDS, FRAGILE: else, if any voting suspect takes it away, or two or more voting rows of the new discs lie above their law line.
- HOLDS: otherwise.

Beside it, no vote: gas share x outward when both are in the fit; new less old discs.

## Second program
Written by another writer from this page and the ring store alone, with its own way of fitting, before it is told this lane's reading. Where the two differ on a word the lane says so and takes the weaker.

## What this cannot say
A HOLDS is no win for the law: ordinary halos make such a pattern. It would say that no law turning ordinary pull into whole pull ring by ring fits measured curves. These discs are not read a second time for this after this lane.
