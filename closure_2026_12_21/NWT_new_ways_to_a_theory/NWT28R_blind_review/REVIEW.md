CONFIRMED WITH CORRECTIONS

# NWT28R: review of NWT28 (8f2a31ce6f)

Information only; adopts nothing; moves no gate word. kappa = 1/2, 5.41 and L* FITTED. Pairs are canonical / alt, never pooled. Blind step: `BLIND_NOTES.md` (5fdf2100a0). It was not fully blind: the lane's headline numbers
were in the task text. Literature numbers from memory are PROVISIONAL.

**In plain words.** The lane is right. Counting gives a galaxy a cold lump of about 30 times its visible weight. Weighing the lonely lens galaxies, with no counting at all, gives 23 to 34 times, if the law is left out. The law alone
already supplies nearly the same weight at every distance. The data hold one of the two, not both. One way out was not seen by the lane: a law that stops within about 15 to 30 kpc.

## What was reproduced

| | this review | lane |
|---|---|---|
| M_200/M_b at lg M_b 10, 10.5, 11 (own code, own sub-lumps, own gas) | 43, 33, 48 (1 sigma 0.18, 0.20, 0.32 dex) | 30, 25, 39 |
| G10a law alone / 6.41 M_b / (a), own grader | 0.0541, 0.0644, 0.1286 / 0.0537, 0.0720, 0.1384 | the same |
| G11a law alone, 6.41, (a), own projection, no neighbours | 137, 129, 1309 / 103, 144, 1496 | 127, 131, 1393 / 95, 149, 1589 |
| the same lump, no law | 0.0688; 492 | 0.0688; 506 |

The four scripts, rerun from the commit with writes sent elsewhere, return their outputs byte for byte; MUTATE exits 1.
The two budgets differ by 0.09 to 0.15 dex, inside the errors. Mine is higher. Half of the gap is my choice of sub-lumps and gas; it would make the clash worse, so nothing leans on it.

## Corrections

1. **RESULT.md 54, "there is room for the law or for the counted halo": say how far the counted halo itself is right, for these lenses.** Between 80 and 400 kpc, no law, the lenses ask for 1.26 +- 0.14, 0.92 +- 0.08, 0.60 +- 0.05 and 0.59 +- 0.04
   of budget (a) in the four mass bins (chi2 0, 10, 9, 11 on 5 points each, the last three poor). So the count is right for the two light bins and too heavy by 0.22 dex for the two heavy ones. That is the lane's own "not average" error at 1.5 sigma. **Most of the 506 is not
   the lump:** it is light bent beyond 0.5 Mpc, where a single lump has nothing and the lane's no-law row has no large-scale neighbours. On the discs' own evidence the count needs no cut (best share 1.06, rms 0.0680).
2. **The missing test, now done: lower the lump to what the lenses themselves ask for, then add the law.** G11a 555 / 676 against 127 / 95. Discs at 0.6 of the lump: 0.0798 / 0.0886. The clash does not come from an unfair count. Caution: that weighing assumes no
   law, so it shows that the two explanations exclude each other, not how heavy the lump is if the law holds.
3. **nwt28_g10a.py 17 and nwt28_g11a.py 21: the cold part is taken as M_200 - M_b.** That turns the baryons that are missing into cold weight. The cold share of a lump is 0.84 of M_200, so (a) is about 25 M_b of cold, not 28 to 29. With that G10a is 0.1151 / 0.1250 and G11a (own)
   960 / 1118. Same word, 25 to 30 per cent smaller chi2. Budget (c) is not affected.
4. **RESULT.md 3 to 8 and 80 ("canonical only"): the alt word leans on the stacking too, through the clip.** Not clipped at 6.41, the stacked budget (2.6 to 1.6 M_b) gives alt G10a 0.0588 and G11a 98.6, which is 3.5 above the law alone, limit 9: BETWEEN. The clip was announced before any number and
   the floor is in the criteria, so the word stands, but both words lean on this rule.
5. **RESULT.md 62 to 70: the right-hand column is not a mass inside 300 kpc.** It is one factor on the whole halo, fitted from 80 kpc to 2.6 Mpc and pulled up by the outer points. Fitted to 400 kpc with the shells free, see Step 3 below: less room inside 100 kpc, more between 100 and 300.
6. **RESULT.md 57: the gas argument is right and stronger than written.** Own numbers: 10 per cent of the missing baryons left in the lump gives 1211 / 1431, all of them 4008 / 4835, against 960 / 1118 with none.
7. **RESULT.md 58, contraction: worth a number.** For 6e10 Msun it raises the lump by about 1.8 at 10 kpc, 1.3 at 20, 1.1 at 30 (form from memory, PROVISIONAL) and the speed at 10 kpc from 226 to 247 km/s canonical, 231 to 251 alt. It goes against the reading.
8. **Not in the lane: a law of short reach.** See the attack below. The sentence "this reading fails" needs the premise that the law reaches past about 60 kpc.
9. RESULT.md 23: "a galaxy like ours sits in a clump of about 30 times" is a mean of the logarithm with a spread of 0.2 dex and more; one galaxy, the Milky Way, may lie a factor 2 off.

## The attacks

- **The two KiDS stacks (NWT29).** Moving all the data up or down by 20 per cent gives law + (a) 1898 / 2142 (down) and 1016 / 1164 (up), law alone 54 / 70 and 328 / 248. The best share goes from none to 0.30 / 0.24. It cannot save the counted lump; it does decide whether a quarter of it fits.
- **The frozen word.** Right by the letter on both footings: at the floor canonical passes G10a and is 3.7 above the law alone, alt fails both. It carries little information: the stacked rule goes below the fair share at every mass, so the canonical word was fixed by grades already on record.
- **More baryons kept.** Without ranking: all baryons in all galaxies are 24 per cent of the fair share of host lumps of 10^11 to 10^13 Msun (43 per cent for 10^12 to 10^13). So the mean lump weighs at least 27 (15) times its galaxy's baryons, or 17 (9) if galaxies are 0.2 dex heavier. The galaxies are counted as they are, so a deeper well cannot
  change this; it can only leave most lumps empty (72 to 96 per cent, lane) or hold hidden gas, which feeds the law and makes the fit worse (correction 6).
- **The law pulling baryons** makes more lumps, not fewer (lane: +2 to +24 per cent). A shrinking reach (NWT26) leaves the count alone and keeps the law at 1 Mpc today, so it does not help.
- **A finite reach does help, if short.** Extra weight frozen beyond r_c, best common share s of the lump: with r_c 15 kpc discs pass for s 0.50 to 0.75 (canonical; alt none), 20 kpc 0.35 to 0.70 / 0.35 to 0.60, 30 kpc 0.15 to 0.60 / 0.10 to 0.50. The whole lump fails at every reach (without the law too, 0.068), and so does the share the lenses weigh mass by
  mass (0.071 or more). The lenses, 80 to 400 kpc, 20 points: that lens-weighed lump alone 30, with a law stopping at 20 kpc 44 / 47, with the law everywhere 459 / 554; law alone 51 / 38. So a law that ends near 20 kpc with about half the counted lump is a near miss, post hoc, with contraction left out. It gives up the law as the cause of the lensing.
- **Milky Way.** 217.9 +- 2.8 km/s at 20 kpc leaves at most 39 / 28 per cent of the lump (2 sigma).
- **Satellites.** Not tested; no stored harness covers them.

**Speeds, 6e10 Msun, at 10 / 20 / 30 kpc in km/s** (blind, point baryons, own budget): law alone 208 / 186 / 179 canonical, 213 / 193 / 186 alt; law + lump 239 / 238 / 244 and 244 / 243 / 249; lump without law 199 / 187 / 190. With a disc and the lane's lump: law + lump 226 / 233 / 238 and 231 / 239 / 243.

## Step 3 by own numbers: least share of the counted lump that must be missing, law in full

| | canonical | alt | lane |
|---|---|---|---|
| inside 30 kpc, discs, all masses | 60 (own budget 68) per cent | 70 (76) | 65 / 74 |
| inside 100 kpc, lens bins lg M_b 10.2, 10.7, 11.0, 11.15 | 37, 85, 96, 94 | 48, 94, 100, 100 | not given |
| inside 300 kpc, same bins | 52, 24, 61, 66 | 65, 33, 67, 72 | 46, 44, 78, 75 / 58, 62, 87, 87 |

Lens rows: best value plus 2 sigma, budget (a), cold share only. Best values inside 100 kpc are 0.35, -0.03, -0.08, -0.04 canonical and 0.24, -0.12, -0.15, -0.11 alt: above lg M_b 10.7 the lenses want none of the lump there.

## The general statement

**If a law adds g(g_N) - g_N = sqrt(g_N^2/4 + a0 g_N) - g_N/2, sourced by baryons alone and still at work past about 60 kpc, and a separate cold component gathers around galaxies as observed growth gives, then the two together put 1.6 to 2.3 times the observed weight around isolated galaxies from 30 to 300 kpc. At most 45 per cent (canonical)
or 35 per cent (alt) of the counted cold lump can be there in discs, and at most about 15 per cent (canonical) or 6 per cent (alt) inside 100 kpc of galaxies above lg M_b 10.7.** A theory of this kind needs a cause that removes the rest, or a law that ends near 15 to 30 kpc.

Premises:
1. The law's strength as above, a0 at either footing, read from baryons only, in force from the disc out to at least 60 kpc (discs) or 100 kpc (lenses), today and at z about 0.3.
2. Cold weight adds linearly to the law's, and light and stars feel the same sum.
3. The cold component is cold, feels only Newton's pull, and has the standard spectrum (sigma8 about 0.81), so its lumps have the standard numbers and NFW-like profiles, concentration within a factor 0.67 to 1.
4. Heavier lumps hold heavier galaxies up to scatter, or, weaker and enough for the mean, baryons in galaxies are as counted.
5. Lensing levels right to 20 per cent; galaxy masses right to 0.2 dex.

Holds for any such theory: the sum rule and the missing shares, whatever the action. Special to this harness: the chi-square values, the lines 0.0660, 73.68 and the limit of 9, the words, the exact edge of 6.8 M_b. **Not covered:** a law read from all matter, a law that weakens where cold mass is present, a cold part that is warm, kicked or
capped, a law of short reach.

## What to quote beside the frozen word

"Canonical BETWEEN, alt BUDGET TOO LARGE, by a rule that adds nine 2 sigma errors one way and stops at the fair share. At the counted budget both rows fail by far on both footings. With errors added in quadrature the word is BUDGET TOO LARGE on both; without the stop at the fair share it would be BETWEEN on both."

## Not checked

The Lean files (read, not compiled); the published mass functions and the contraction formula against their sources; satellites; clusters; the raw-shear stack; Li et al.'s lenses; the kick statements of Step 3; a simulation with the law on; late-type lenses split from early ones; the lane's NWT26 growth numbers.

Files: blind_budget.py, blind_room.py, attack.py, attack2.py, unclipped.py, rerun.py, with outputs.
