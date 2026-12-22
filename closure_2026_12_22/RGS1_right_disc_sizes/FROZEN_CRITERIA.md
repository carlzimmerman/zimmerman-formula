# RGS1: the straight-disc lanes graded again with the right disc sizes

2026-12-22. Committed alone, before any program or number of this lane. Information only; adopts nothing; moves no gate word. kappa = 1/2, 5.41 and L* FITTED. Footings canonical (a0 9.3603e-11) and alt (1.1312e-10 m/s^2) graded apart, never pooled. Cold dark energy, never a particle.

## Why

SYN14 took the scale length of each edge-on disc as R_d = TH50/0.941. The catalogue's TH50 is the half-light axis of a flattened two-dimensional fit; for an edge-on exponential disc it is 1.332, 1.569, 1.708 R_d for heights 0.1, 0.2, 0.3 (`../SDA1_straight_discs_aqual/sda1_size.out`). So the discs were taken 1.4 to 1.8 times too large. Small discs are stiffer and bend less: every forecast shrinks and every distance quoted was too big.
The lanes also made no allowance for chance errors in masses, sizes and missing neighbours, which pull a true 1 down to 0.59 (`sda1_scatter2.out`). SDA1 is corrected. SYN14, SYN15, SYN16, CLF1 and CLF2 are not. This lane does it.

**Not blind.** The old fits are known (no bend, A near 0, in all of them), and SDA1's correction is known (17 errors became 9, or 5 with chance errors). What is open is only how far each word survives. Words can get weaker here; a word that gets stronger is a sign of a fault and is looked into.

## What is changed, and nothing else

1. R_d = TH50/k with k = 1.332, 1.569, 1.708; q = G M_b/(a0 R_d^2), the disc's own pull at 3 R_d, the holding pull of the halo and the cut on strong pulls follow. The window of the measurement is 3 TH50 = 3 k R_d in the forecast.
2. The loss from seeing is SYN14's, disc by disc, unchanged (as in SDA1).
3. Noise: four free widths, now by the size of the forecast and not by angular size: the discs of a fit are ranked by |forecast|, lower 75 per cent, to 95, to 99, top 1 per cent. (SDA1 needed this; no sign enters.)
4. Neighbours, depths, pulls, likelihood, sign flips: each lane's own stored files and code.

**Known answer first.** With k = 0.941, the old noise bins and the old window, the programs must return the old lanes' numbers: SYN14's and SYN15's A to 0.002, SYN16's, CLF1's and CLF2's to 0.005.

## Chance errors

- Lanes whose pull comes from everything around (SYN15, CLF1 parts B and D): SDA1's factor 0.59.
- SYN14: its own factor, computed here in SDA1's way (400 discs; 0.3 dex in each neighbour's mass, 0.2 in the disc's own, 0.1 in its size, 30 per cent of the neighbours missing) with its reach (n = 8), its halo, and 0.2 dex in the halo's mass. The smallest over the cases counts.
- SYN16, CLF1 part C, CLF2, SYN15's halo rows: the smaller of the two. For SYN16 and CLF this is borrowed, not derived.

**Each word is given twice: least allowed value 0.55, and 0.55 times the factor. The weaker one is the lane's word.**

## Mocks, before each real fit

Real shapes with random signs plus a planted 0, 0.55 and 1, 100 each, at the middle size. The planted value must come back within the largest of the stated error, three errors of the mean, and 0.05 (SDA1's own fit came back 4 per cent high at 1). The stated error must be right within 20 per cent; if the scatter is more than that, the case's error is multiplied by the ratio and the case stays open. If a planted value does not come back, the case is CLOSED and gets no word.

## The words

Each lane's own lines: 0.55 (or the lowered value) at 5 errors RULED OUT, at 3 STRAINED; NO POWER if that value is less than 3 errors tall; SEEN if A is 5 errors from 0 and between the value and 1.8; else NOT DECIDED. The kindest of the three sizes counts, always.

- **SYN14:** n 8 and n 10, slopes 0.5 and 1, halo rigid, live (SYN14's) and live (the second program's; it joins the word now, since it was the harder one). Kindest case, both reaches. **Reported:** halo thinned to 0.7, 0.5, 0.35, 0.2, 0.1; lone discs, pairs, groups; i band; strongest 1 and 10 per cent out; no reach limit; sizes x 0.8; own mass x 2; pulls x 0.7.
- **SYN15:** AQUAL form without limit, with n 8 and n 10. Its settled case without limit is SDA1's (10.7 / 11.1, and 6.0 / 6.3 with chance errors) and must come back within 0.3. New: the reach rows, and the rows with a cold halo of share 0.003 to 1 (rigid, live, slopes 0.5 and 1). The claim "with any amount of cold halo" stands only if every share is RULED OUT in the kindest size. QUMOND stays NO POWER (smaller bends); not run.
- **SYN16 A:** its three readings, its lane word (RULED OUT INSIDE HALOS TOO, THE EDGE LEAVES ROOM, MIXED), its frozen cut and the fair cut beside it. **B:** the smallest falling part that is allowed, with its table solved again for the new window; also R_3 and half of it.
- **CLF1** (its words are withdrawn for galaxies free to fall since CLF4; graded again only so that the numbers on the page are right): B; C for each k; D for each lam with its bends solved again.
- **CLF2** (the same remark): every mu_K, halos to R_3; the lane word follows from its own rules with the unchanged ceilings.

**[FRAGILE]** is added if leaving out the strongest 1 per cent of the forecasts, or the i band, changes the word.

**Second programs.** The blind second programs of SYN14, SYN16, CLF1 (k 1.5, 2, 3) and CLF2 (mu_K 0, 2, 6.3), by other authors, are run again with only the size and the window changed. If one gives a stronger word than the first program, the weaker stays; if a weaker one, the page says so and the lane's word is the weaker.

**MUTATE.** A planted 1 must change SYN14's and SYN15's words; exit 1.

## Other lanes that use these sizes

NWT33's addition, OVL1, BLW3, BLW6, BRC3, ALL17, CLF4 part A read the same table or q. They are listed with what the change does to them, not run again. Pages that quote old numbers are listed. SYN17 and SYN18 do not use the edge-on sample.

## Expected, written now

SYN14: 0.55 at about 7 errors (4 to 11), lowered value at about 4 (2 to 6.5): STRAINED 0.55, RULED OUT 0.2, NOT DECIDED or NO POWER 0.25. SYN15 with reach: STRAINED 0.6. "Any amount of cold halo": falls 0.75. SYN16 A: THE EDGE LEAVES ROOM 0.8. CLF1 B: weaker than before 0.6; C: k_max grows 0.85. CLF2: upper end of the ruled-out range falls below 3.5 per Mpc 0.6.

Termination line: RGS1; information only; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
