# The clock that weighs all matter, with galaxies of measured size: rule and lines, before the programs (27 December 2026)

**Question.** The [clock whose switch weighs all matter](../README.md) failed on one steady pull, on the light and on *nowhere both*. But its model galaxies, inherited from an older clock, were far too wide. Does it still fail when stars, cold gas and hot gas sit where they are measured?

**A second try after a failure.** The rule is not touched: every number of [LINE_WEIGH.md](../LINE_WEIGH.md) stays (kick 300 km/s, step 10^12.5 to 10^13.28 Msun, reading over a third of an e-fold, push by exact variation). Only the galaxies change. Whatever comes out can at most be called open, not adopted.

## The galaxies ([galaxy.py](galaxy.py), [galaxy.out](galaxy.out))

The mass a model is named by is stars plus cold gas, as in the measured law.

| part | how much | where | from |
|---|---|---|---|
| stars | rest of the named mass | exponential disc, half-light radius 4.5 kpc at 10^10.5 Msun, slope 0.255 | fit to 160 discs of [SPARC](../../../../../../../real_research/data/SPARC_Lelli2016c.mrt), scatter 0.21 dex |
| cold gas | gas over stars 0.32 at 10^10.5, slope -0.588 | exponential, scale 0.3 of the hydrogen radius (21.7 kpc at 10^10.5, slope 0.342) | the same discs |
| hot gas | what falls in after that: 1.2 times the named mass inside the zone | falls as r^-1.2 out to 363 kpc at 1e11, edge as mass^(1/3) | slope: X-ray light of stacked lone and central galaxies, beta 0.37 to 0.43 ([Zhang and others 2024](https://arxiv.org/abs/2401.17308)); amount: what the earlier runs held inside their zones, **not measured** |

**How it is put in.** When a shell of ordinary matter turns round it is given the spin with which it comes to rest at its measured radius, reckoned with the pull of the law or of all matter there, whichever is greater. Never farther out than 0.7 of the radius where it turned. After that nothing holds it by hand: if the pull changes, it moves. Its own pull is softened inside 1 kpc. Galaxies are round and have today's sizes from the start; both are simplifications.

**One more change, and it is the kinder one.** Shells of ordinary matter that meet share their momentum. The old program let an inner shell carry all outer ones along, which makes momentum from nothing. I know that sharing took the last losses away in compact galaxies (0 of 14 against 6 of 28). So the old way stays as a row that can change the word.

Shells: 240 (program one) and 320 (program two) of ordinary matter, 2,000 of cold dark energy and more outside.

## What I know by hand ([by_hand_real.out](by_hand_real.out))

At rest, with the cold dark energy as the clock without this switch leaves it: the switch reads dark nowhere in the zone up to 1e11 Msun, in 3 to 11 per cent of it at 10^11.25, in 15 to 23 per cent at 10^11.5 (from about 170 to 300 kpc outward), in a quarter to a third above. Three times wider or hot gas at half or twice the radius hardly change that. Shells that part into layers are not in this reckoning.

## Lines (canonical and alt, never pooled)

Seven masses: 1e10 to 10^11.5 Msun, a quarter of a dex apart.

| | number | word |
|---|---|---|
| **H1, one pull** | a galaxy is *lost* if at 15, 30 or 100 kpc the pull on ordinary matter (kick and push counted) is on average more than 10 per cent off the law's from z = 0.5 on, or swings by 0.3 or more, or its run stops | PASS none of seven lost, STRAINED one, FAIL two or more |
| **H2, it forms** | lateness against the same patch with no law, 1e10 and 1e11; patches that never turn round stay dark (under 0.01) | PASS to 10 per cent, STRAINED to 20, FAIL beyond or not dark |
| **H3, nowhere both** | galaxies of the seven where the pull, 10 to 1,000 kpc, from z = 0.5 on, ever passes 1.1 times the larger of the two | PASS none, STRAINED one, FAIL two or more |
| **L, light** | as in LINE_WEIGH, from the runs' own pull | AGREES / STRAINED / FAILS |
| **C, companions** | as there | PASS / STRAINED / FAIL |
| **E, heavy ellipticals** | as there, lumps from these runs | PASS / STRAINED / FAIL |
| **T, groups and clusters** | as there; no model galaxy enters. Known: CURED | |
| **Z1, Z2, Z3, P, galaxies inside clusters** | as there, lone galaxies from these runs | as there |

**What is new against the old lines.** H1 asks every mass and also 15 kpc, where real discs are measured; the old one asked four numbers. H2 has a middle word: the kick's clock *without* this switch already sits at +10 per cent for 1e10 Msun with compact galaxies, so the old edge would be a throw of a coin. That is kinder. H3 asks seven masses, not three.

**The words** as in LINE_WEIGH: HOLDS, STRAINED, FAILS AT (both programs), CANNOT TELL AT (one program).

**FRAGILE** if one of these rows changes the word or the list of failures, or, if nothing fails, brings a failure:

- galaxies 1.6 times as wide and 1.6 times as small (the scatter of real discs); hot gas at half and at twice the radius
- old way of shells meeting (program one; program two has no such rule)
- reading half and twice as wide; step 12.75 to 13.25; kick 250 and 350; gathered near z = 4 and near z = 1; twice the clock shells
- E with Kroupa and with Salpeter stars; clusters of 1e14 and 10^14.5; one disc in two inside

Rows are run at nine masses (9.5, the seven, 12), the graded clock at thirteen.

**Told beside, no vote:** the same galaxies on the kick's clock without this switch; without the push; 10^11.75 and 1e12; discs lost at 15 kpc alone.

A run that stops is made again with a floor under the law's strength, then with finer steps, as before. If it still stops, the galaxy counts as lost.

## Known answers, before any row counts

(a) with the new galaxies switched off, `weigh.c` gives its old numbers back, digit for digit. (b) Both programs' seats agree with galaxy.py to 1 per cent. (c) Today half and nine tenths of the named mass lie within 15 per cent of the measured radii, in both programs, on the clock without this switch, for 1e10, 1e11 and 10^11.5. If (c) fails for a galaxy, the way matter is put in is mended before anything is graded.

## Not blind

I know the 28 of 28, 16 of 28 and 6 of 28 lost in wide, middling and compact galaxies, that light AGREES for compact ones on both footings, and everything on the page before. New are 15 kpc, hot gas set apart, and the three parts together.

**Expected:** H1 PASS 0.35, STRAINED 0.25. H2 PASS or STRAINED 0.8. H3 PASS 0.6. L AGREES 0.7. C PASS 0.85. E PASS or STRAINED 0.8. Z's no failure 0.8. The word: HOLDS 0.15, STRAINED 0.35, CANNOT TELL 0.2, FAILS 0.3. FRAGILE 0.75.

Information only; adopts nothing; no gate word moves; kappa = 1/2 and 5.41 FITTED; footings never pooled.
