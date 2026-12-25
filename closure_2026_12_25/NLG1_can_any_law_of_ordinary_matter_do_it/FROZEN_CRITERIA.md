# NLG1: can any law of gravity made from ordinary matter alone hold both star clusters and dwarf galaxies?

TEST lane. INFORMATION ONLY: adopts nothing, moves no gate word. Written before the reading program exists. Committed alone.

**Not blind.** The speeds of these objects are published and I know several of them (Draco near 9 km/s, NGC 2419 near 4.7, Palomar 14 below 1). I expect both words below to come out RULED OUT. What I have not computed is the best fit of any law to all of them, or how much room is left. So the rules are made to favour the laws under test.

## Why
Earlier lanes tested one law with one a0 at a time: the outer star clusters move too slowly for it and the faint dwarf galaxies too fast. A defender can always change the function, the constant, or the rule for the outside pull. This lane asks the question with none of them chosen: **is there any function at all** that gives both sets of speeds from ordinary matter?

## The two classes of laws
A body has ordinary mass M, size r (half the light inside, projected) and distance R from the Milky Way, which sets the outside pull. A law gives its speed spread S(M, r, R). Nothing else enters.

- **Class 1, "more pull is never slower".** With the rest held, S does not fall with M, does not rise with r, does not fall with R (a weaker outside pull never slows a body), and no exponent is steeper than Newton's: at most 1/2 in M, 1/2 in 1/r, 1/2 in R. It holds Newton and MOND (AQUAL and QUMOND) with **every** a0, **every** usual interpolating function, and with or without the outside effect, for bodies of like shape.
- **Class 2, "no steeper than Newton".** S may rise or fall with each of the three, but no exponent is larger than 1/2 either way. It also holds laws with a floor in the pull. Class 1 lies inside class 2.

For any two bodies i, j class 1 says: ln S_i - ln S_j <= 1/2 [ln M_i/M_j]+ + 1/2 [ln r_j/r_i]+ + 1/2 [ln R_i/R_j]+ (a plus sign means: only if positive). Class 2 says the same with absolute values.

**Not covered:** laws where the speed depends on a body's past (modified inertia, memory), and bodies out of balance.

## Data, all on disk before today
- **Dwarfs:** Local Volume Database, `_external_data/sdr1/lvdb_dwarf_mw.csv`: confirmed galaxies of the Milky Way with a measured spread (no upper limits). Out: LMC, SMC, Sagittarius (being torn apart).
- **Clusters:** Baumgardt's table and speed profiles (`real_research/data/globular_clusters/`): line-of-sight bins (type RV) with 15 stars or more in all. Spread = root of the star-weighted mean of the squares. This leans high, since the measured stars crowd to the middle; that favours the laws.
- **Mass:** light times 2.0 for both. A cluster's light is its table mass over its table mass-to-light ratio. A dwarf's is from M_V.
- **Size:** projected half-light radius; dwarfs' made round (times the root of 1 - ellipticity).

## Room given to the laws
Every pair gets extra room on top: 0.3 dex in mass (a factor 2), 0.1 dex in size, 0.05 dex in distance, each times 1/2: **0.52 in ln S, a factor 1.68 in speed**, on top of the errors. Errors: the published one on the side facing the law (lower for dwarfs, upper for clusters), in ln, with 0.10 added in quadrature.

## Reading
Best S for all bodies at once: least chi-square under all pair rules. **T = chi2(all) - chi2(clusters alone) - chi2(dwarfs alone):** the price of one law for both kinds. Chance: 1,000 made-up sets drawn from the best S with the same errors.

**Words, one for each class of laws:**
- **RULED OUT**: chance below 1 in 1,000, and still below 1 in 100 after each of these: any one body taken out; the three dwarfs that cost most taken out; dwarfs with M_V brighter than -7 only (hundreds of stars each, doubles cannot matter); and the room in mass raised to a factor 3.
- **RULED OUT, FRAGILE**: the first holds, one of the others does not (named).
- **HOLDS**: chance above 1 in 20.
- **CANNOT TELL**: anything else, or a failed control.

**Also reported, no word:** the factor by which every dwarf's ordinary mass would have to be raised for the chance to reach 1 in 20 (no room, and with room); the ten dearest pairs; the same without clusters inside 30 kpc; faint dwarfs' speeds corrected for doubles where a table on disk has them.

## Controls, before the reading
1. **A true law passes.** Speeds made with MOND (three functions, a0 of 0.6, 1.2 and 2.4e-10, outside effect on), mass scatter 0.15 dex, sizes 0.05 dex, the real errors: at most 1 set in 100 of 300 may read chance below 1 in 1,000. Newton the same.
2. **Something carried is caught.** The same with the dwarfs' speeds tripled: class 1 must read chance below 1 in 1,000 in 9 of 10 sets. If class 2 does not reach that, it is said, and a HOLDS from class 2 becomes CANNOT TELL.
3. **The class is what I say it is.** The pair rule of class 1 checked on 100,000 random pairs of like-shaped bodies in QUMOND with an outside pull, five functions: no breach.

## What each outcome means
RULED OUT in class 1: gravity set by ordinary matter alone, MOND of every kind included, needs its dwarfs out of balance. Then something else is carried by the dwarfs and not by the clusters: a cold halo as in form B, or an ordinary halo. **It would be no win over ordinary halos, which say the same.** HOLDS: the earlier lanes' "too slow, too fast" rests on the function they chose.

**Balance.** Tides and doubles were tested in this record against the law with one a0 (X20, X25: not the cause). This lane adds only a sum: a body whose stars move at m times what its own pull can hold flies apart in about r / S; the number of dwarfs that would have to be caught in that act is reported.

A second program, written from this page by an agent that has not seen the first, is due before any word is quoted. Termination line: NLG1; moves no gate word; kappa = 1/2 and 5.41 FITTED and not used here; Carl's.
