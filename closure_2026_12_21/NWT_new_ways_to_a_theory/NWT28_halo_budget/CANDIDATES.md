# NWT28 CANDIDATES: committed alone, before any number of this lane

Criteria: `../FROZEN_CRITERIA_NWT28_29.md` (24c1d30b0c), part NWT28, header and Controls; `../FROZEN_CRITERIA.md` section 4. Information only; adopts nothing; moves no gate word;
kappa = 1/2, 5.41 and L* FITTED; footings canonical / alt never pooled.
This lane uses standard gravitational growth of a cold component **because reading B itself demands it**: there the cold part does not feel the law. The component is cold dark energy.

## Record check

Searched: `git grep` for abundance matching, mass functions, halo relations, reading B / L-bar with heavier halos, and every NWT, SYN and SHO result.

- **Partly done, and it was missed in the criteria.** DCS1 (`dcs1_gal.py`, halo R1) already put the record's stellar-to-halo relation (Moster et al. 2013) around SPARC with the law on
  baryons only: G10a rms **0.2198 / 0.2287**, FAILS. It was reported in one table row and no later lane used it. So the direction of the G10a row is known before this lane starts.
- **Not done:** that mass in G11a with the law on; a budget counted from the framework's own spectrum with stated errors; a lowest budget; which mass would be allowed.
- Without the law, the standard halos fail the same rows in the same harnesses: G10a 0.1535 (RVL1), G11a 8954 at the harness's corrected masses, 1803 on Chabrier masses (LFX1). So a fail here
  is not by itself special to reading B. **Newton plus the same halos is therefore printed beside every row.**
- PD1's 59.5 M_b is not an independent count: PD1's set-up gives the galaxy an LCDM-like kept share of baryons (MLE2 says so: F_b about 0.09). It is a consistency number.
- SYN1 grades capped and *light* uncapped halos on Li et al.; NWT29 grades profiles of at most 5.41 M_b. No overlap.
Verdict: go on; the lane is not done.

## Step 1 choices

**(a) counting.** z = 0. Spectrum: the record's own (CFG556: no-wiggle Eisenstein-Hu, Omega_m 0.314, h 0.6736, n 0.965, sigma8 0.811). Lumps: Tinker 2008 at 200 times the mean density,
turned into M_200 (critical) with CFG556's NFW. Sub-lumps: Giocoli et al. 2008, mass at infall (form and numbers as in LIP2's post hoc file), **half of them counted**.
Galaxies: the GAMA stellar mass function on the record (Baldry et al. 2012: 10.66, 3.96e-3, -0.35, 0.79e-3, -1.47, h 0.7) with the record's gas relation M_b = M* (1 + 10^(6.63 - 0.69 lg M*)), the one G11a's harness uses.
Match in rank with 0.2 dex scatter in lg M_b at fixed lump mass, solved so that the scattered relation returns the galaxy counts. M_200(M_b) = mean of lg M_200 at fixed M_b (below the
mean mass, so kind to reading B). Below M_b 1e9 and above 1e12 the ratio is held at its edge value.

**(b)** (59.5 + 1) M_b inside the turnaround radius (density 11.81 times the mean, CFG556), turned into M_200 with a Duffy NFW carried out to that radius.
**(c)** 6.41 M_b.

**Errors of (a).** One sigma each, applied at 2 sigma *all at once* in the direction that lowers M_200, in one rerun of the matching where possible:

| item | 1 sigma | what "lowest" uses |
|---|---|---|
| lump mass function (fit, form) | 10 % in number | -20 % |
| spectrum | sigma8 0.015, Omega_m 0.01 | whichever sign lowers |
| galaxy counts (cosmic variance, faint end) | 10 % | +20 % |
| mass scale of the galaxies (stars, IMF, gas) | 0.10 dex | galaxies 0.2 dex heavier |
| scatter | 0.05 dex | 0.30 dex |
| law pulls baryons: lump counts | from the run below, at least 5 % | at least -10 % |
| sub-lumps | half +- a quarter | none counted |
| epoch (z 0.3 instead of 0) | half the difference | the full difference, if it lowers |
| **SPARC discs and isolated lenses are not average**: late types and lonely galaxies sit in lighter lumps | 0.15 dex | -0.30 dex |

The last item: LIP3's isolation veto lowers the mean mass 0.10 dex; that blue galaxies sit in lighter lumps is from memory of lensing work (PROVISIONAL), so 0.15 is generous. It is
applied to rotation and lensing alike because one halo must serve both. The sum of all 2 sigma shifts is far more than 2 sigma likely; the criteria ask for it, and the root-sum-square
version is printed too. A lump cannot hold less than its fair-share mass: the lowest budget is not taken below 6.41 M_b (clip printed if used).

**Variants of (a)** (do not set the word): Sheth-Tormen (LIP2) and Press-Schechter lumps; NWT26's spectrum; all / no sub-lumps; galaxy functions from memory, PROVISIONAL: Wright et al. 2017
(10.78, 2.93e-3, -0.62, 0.63e-3, -1.50) and Driver et al. 2022 (10.745, 10^-2.437, -0.466, 10^-3.201, -1.530); scatter 0.1, 0.3, 0.4 (a stand-in for "the law changed who lives where").

**Is counting fair here?** Rank matching assumes heavier lumps hold heavier galaxies up to the scatter. The law pulls baryons only and could move them between lumps. So I also print a statement
that needs no ranking: how many lumps above a given mass there are per galaxy above the matching M_b. If galaxies are to live in lumps of 6.41 M_b, the rest must be empty.

**The law's effect on lump counts:** NWT26's growth code (read-only) for a law reaching 1 Mpc (n = 2, its xi) and for n = 10 at its lens edge, k 0.05 to 10; spectrum multiplied by the squared ratio; counts redone.

**Gas outside the disc.** If baryons around a galaxy count towards M_b, the ratio M_200/M_b falls but the halo does not, and those baryons source the law too. Printed: G11a with budget (a)'s halo and the law
sourced by the missing fair share as well, spread like the halo. Not in the word.
**Contraction.** The law does not act on the cold part, so only Newton's pull of the baryons contracts it, which raises the inner mass; not applied (kind to reading B). Expansion is covered by concentration x 0.67.

## Step 2

`dcs1_gal.py`'s grader and `nwt7_g11a.py`'s harness, unchanged; only M_200(M_b) replaced. Arms: budget (a), lowest, (b), (c), each with concentration x 1 and x 0.67, and Newton plus the same halo. The word is read at
concentration x 1; if x 0.67 gives another word it is printed as FRAGILE. "Worse than the law alone" uses 127.03 / 95.08.
Milky Way: sealed RM-v curve squared plus G M_cold / r for the Galaxy's own M_b (sealed baryon profile), scored against MGR1's repaired curve by LFL1's unchanged scorer, plus the published V(20 kpc) 217.9 +- 2.8.
Satellites: the stored harness (GB1) concerns masses of 1e5 to 1e7 Msun, below the budget's range; not run.

## Step 3

The harness is linear in enclosed mass. For budget (a)'s halo shape times a factor s: largest s that passes G10a, by galaxy mass bin (lg M_b edges 9.5, 10.25, 10.9; bin line 0.0660, or the law's own rms if that is already above); and per lens bin the best s >= 0 and
the largest s with chi2 no worse than the law alone and, separately, within 4 of the best. The missing share is 1 - s, quoted inside 30 kpc (rotation) and inside 300 kpc (lensing).

## MUTATE, Lean

MUTATE: budget (a) divided by 10, no clip: the word must change, exit 1. Lean: matching is monotone in both counts; the number of lumps left without a galaxy; the fair-share floor; extra cold mass and extra
baryons both raise the pull. Twin with altered statements must fail.

## Expected

BUDGET TOO LARGE 85 per cent canonical, 90 alt (DCS1's R1 row makes G10a at budget (a) nearly certain). Ratio near 40 at lg M_b 10.75. Doubt sits in the lowest budget only: with nine errors stacked it may come close to 6.41 M_b, where canonical passes G10a.
