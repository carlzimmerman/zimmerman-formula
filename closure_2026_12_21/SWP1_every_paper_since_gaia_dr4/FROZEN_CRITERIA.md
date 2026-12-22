# SWP1 CRITERIA: every arXiv paper since the Gaia DR4 release, and the two that can test form B and never did

Committed alone, before the script, the measurement files and any score. Canonical a0 = 9.36e-11 m/s^2, alt 1.131e-10, never pooled. kappa = 1/2, 5.41 and L* FITTED. Information; the card moves only by Carl's decision.

## What is already known (not blind)

- All abstracts and numbers below were read before this file. By hand: the mass inside 50 kpc gives 169.5 +- 3.0 km/s, about 2.2 sigma below form B's sealed band on canonical and 4.7 below it on alt. The asteroid limit lies far
  below the bare law's extra pull and far above form B's.
- The gate rule used in T2 was committed (425ad577a1) and public (5fb3b9548d) before this search began.

## 1. The list

The union of two arXiv searches made on 21 December 2026, papers submitted 2 to 19 December: (a) title or abstract names Gaia or DR4 (249); (b) topics without the word Gaia: gravity laws, rotation curves and Milky Way mass, streams,
clusters and dwarf galaxies (73). Together 295. One line per paper: TESTED (lane) / TESTED HERE / LATER (what is missing) / INPUT (feeds an input or an error budget) / OTHER THEORY / NO TEST, and whether the abstract was read or only the
title. Every abstract is searched by machine for gravity words, and each hit is read.

## 2. T1: extra mass in the asteroid belt (arXiv:2612.31722, 79,363 Gaia DR4 transits of 1,777 asteroids)

- Limits, one-sided 95 %: L1 uniform density 8.90e-15 kg/m^3 (97 % of its weight from 1.5 to 3.5 au); L2 density in a 0.25 au window at 2.405 au 10.52e-15 kg/m^3; L3 extra mass between 1.5 and 3.5 au, eight shells, 6.76e21 kg.
- An extra pull a(r) toward the Sun looks like a mass a r^2 / G. Compared: that mass between 1.5 and 3.5 au with L3, its mean density with L1, its density in the window with L2.
- Bare law: a = g - g_N with g^2 / (a0 + g) = g_N and no screening. Form B: the record's G M / L*^2 at L* = 21.7 pc (canonical) and 22.9 pc (alt), and, as its worst case on record, 0.617 of 1.4e-15 m/s^2 at Mars (moving Sun), once
  constant with radius and once growing in proportion to it.
- Word per law and footing: PASSES if all three lie under the limits, FAILS if all three lie over, MIXED otherwise. Printed beside it: by what factor, and whether the planets already set a tighter line.

## 3. T2: the Milky Way's mass inside 50 kpc (arXiv:2612.27403, halo stars at 30 to 160 kpc with Gaia DR4 proper motions) in gate G12

- **Why it counts.** Decision 2026-11-24b, section 4, and the qualification rules Q1 to Q6 of 20 December (DR4LIT6): released DR4 data, a public preprint, not ours, halo stars, a radius the stars reach. Row P5 is defined as the
  halo-star circular speed at 30, 40, 50 and 60 kpc, "in-plane, = spherical equivalent", so the mass inside 50 kpc is the sealed quantity: V = sqrt(G M / r). The scan DR4LIT7 listed the paper with "no V_c at a registered radius"; that
  is corrected here. The masses inside 20 kpc of two other DR4 papers stay out as before: row P2 is an in-plane speed, and the disc makes it differ from the spherical one.
- **Value.** The paper gives three results for three ways to remove the Sagittarius stream: 3.34 (+0.13 -0.11), 3.27 (+0.13 -0.10), 3.28 (+0.14 -0.12) x 1e11 solar masses. The first listed is the primary; the error is the mean of its
  two sides; no systematic part is added because the paper states none (DR4LIT6, section 3), and its own list of limits is quoted beside the word. The other two are scored as well. If the three votes differ, the paper has no vote.
- **Word.** `g12_rule.py` with the new measurement file; both scorers and the rule unedited. Expected: canonical NOT DECIDED, alt FAILS.
- **Checks that must hold, or no vote is cast:** C1 the numbers read twice, from the HTML and from the PDF. C2 the mass is the total, not the dark part alone: with the paper's own stars and halo form its numbers must return about the
  235 km/s at the Sun that it states. C3 the vote is the same with the upper error alone and with the sealed spherical speeds instead of the in-plane ones. C4 planted values: the middle of form B's band must read "not against", a value
  4 sigma below it with the fitted halo right must read "against", on each footing.
- **Information, no vote:** the extra error that would take the vote away; the predicted halo (four masses) on the same number; DESI's mass at the same radius (arXiv:2611.05518, older proper motions); the paper's own model continued to
  30, 40 and 60 kpc, where it prints no number; the total mass from DR4 satellites (arXiv:2612.23194).

## What this cannot do

It adopts nothing and moves no gate word. One paper with statistical errors only is a vote under the rule, not a proof.
