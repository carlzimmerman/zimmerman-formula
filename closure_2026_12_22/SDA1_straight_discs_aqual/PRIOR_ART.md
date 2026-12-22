# SDA1 prior art: has anyone tested whether edge-on discs bend away from the outside pull in MOND?

2026-12-22. Web reading only, for the draft paper. Every paper listed without a mark was opened and its full text searched. "Abstract only" and "not opened" are marked. Wording is paraphrased with the place in the paper, so the exact words can be checked there; there is one direct quote.

## Answer first (question 4)

**No published test was found that sets the bend of edge-on discs against the outside field in MOND, AQUAL or QUMOND.** Searched: all 32 papers citing arXiv:2011.12293 and all 26 citing astro-ph/0001146 (INSPIRE lists, titles read, likely ones opened), the lists citing 1807.11742 and 1303.0295 (filtered by keyword), arXiv and INSPIRE title and abstract searches, and nine web searches on warps. The December 2026 MOND white paper (arXiv:2612.15663, 100+ authors) mentions warps from the external field effect (EFE) and, by keyword search of its text, names no such test. "None found" is the right wording; it does not prove there is none.

**But the same measurement has already been compared with the direction of an outside field, and also gave nothing.** arXiv:2610.24618 correlates the same w1 of the same 3,968 discs with the pull of the matter around them, for a force on dark matter only. The bend it looks for has the SAME sense as MOND's (arms away from the pull). The paper must say this in its first paragraph. What is new is only the AQUAL forecast, disc by disc, and its size.

## 1. arXiv:2610.24618, the data paper

- **Title:** Galactic warps constrain equivalence-principle violation in the dark sector. **Authors:** Harry Desmond, Pedro G. Ferreira (two only).
- **Date:** v1, 17 October 2026 (PDF dated 20 October). **Status:** preprint; the comment says to be submitted to Phys. Rev. D. No journal reference on 22 December 2026. https://arxiv.org/abs/2610.24618
- **w1:** Eq. (3), Sec. III: the integral of |x| z'(x) over |x| < Lx = 3 Reff, divided by Lx^3, with z' the r-band midline height minus its mean. Zero for tilts and S-shapes; the sign gives the side of the sky.
- **Four things that matter for reuse:**
  1. The released w1 is not the direct sum. It is a fit of z = a + b x + K |x|^0.5 turned into w1 (Sec. III). A MOND bowl has another radial shape, so the forecast has to go through the same fit.
  2. Sample: 4,345 discs, 4,189 with images, 4,011 resolved, 3,968 kept (Sec. III).
  3. Median error of w1 is 1.1e-4; the discs scatter by 1.4e-3, nearly all real.
  4. The disc's own gravity cuts the predicted bend: their factor S_i has median 0.27 (Sec. IV B). This is for their force, not for MOND.
- **Their result with a free sign:** Delta G/G = (-4.6 +- 3.2)e-4 in r and (-6.2 +- 4.3)e-4 in i; with foreground stars masked (-1.7 +- 3.1)e-4 and (-1.8 +- 4.1)e-4 (Sec. V). Bound below 7.7e-4 at 95 per cent.
- **Their field is close to an ordinary outside pull:** in the long-range limit it is (1 - f_b) times the Newtonian field (Sec. VII), computed up to 20 Mpc range (App. A).
- **MOND:** the words MOND, AQUAL, QUMOND, Milgrom and "external field" appear nowhere in the text or references. The claim is not tested there.
- **Licence:** data CC BY 4.0, https://zenodo.org/records/23343105 (v1.0, 17 October 2026; creators Harry Desmond, Pedro Ferreira). Paper CC BY 4.0. Code MIT, https://github.com/harrydesmond/dark-fifth-force-warps

## 2. arXiv:2011.12293, where the test was proposed

- **Reference:** I. Banik, I. Thies, G. Candlish, B. Famaey, R. Ibata, P. Kroupa, "The global stability of M33 in MOND", ApJ 905, 135 (2020), doi 10.3847/1538-4357/abc623. Read in v4 (6 March 2022; Eq. 34 fixed). https://arxiv.org/abs/2011.12293
- **Place:** Sec. 4.5.1, "The external field warp"; the numbers are in Sec. 4.4.
- **Direction:** edge-on discs "should curve away from g_ext" (Sec. 4.5.1). So: arms on the side opposite to the pull. Same in Sec. 4.4 (Fig. 26) and in the conclusions.
- **Size:** about -0.15 kpc at 10 kpc for M33 (6.5e9 solar masses) in a field of 0.07 a0 along the spin axis (Fig. 26). Their hand formula, Eqs. (35) and (36), gives -0.061 kpc.
- **Which theory:** a **QUMOND** simulation (Phantom of RAMSES). AQUAL was NOT run. Sec. 2 says the results can probably be generalised to AQUAL.
- **Time:** clear after 1 Gyr, settled at about 2.5 Gyr (Fig. 28).
- **How to detect it:** three ways, namely a round bowl, its direction against the field, and its size.
- **Caveats they give:**
  - no warp if the field lies in the disc plane;
  - the field in the simulation is constant; the conclusions ask for a time-varying one;
  - choose discs that look the same on both sides, since a satellite bends one side more;
  - leave out interacting galaxies;
  - run the same analysis on mock images from a standard-cosmology simulation.
- They name the Desmond and Ferreira warp work and suggest redoing it for MOND. **So the idea of this paper is theirs and must be credited.**

## 3. Brada and Milgrom 2000

- **Reference:** R. Brada, M. Milgrom, "The Modified Dynamics is Conducive to Galactic Warp Formation", ApJ 531, L21 to L24 (2000), doi 10.1086/312510 (Crossref). https://arxiv.org/abs/astro-ph/0001146
- **Theory:** AQUAL (their Eq. 1), mu = x/sqrt(1+x^2), solved for a rigid disc in a constant field, with test-particle orbits (Sec. 2). Not a living disc.
- **Bowls:** one remark in Sec. 5. A field perpendicular to the disc keeps the round symmetry but breaks up-down, which might give bowl-shaped warps. **No direction, no size and no figure for the bowl.** They ran only a field at 45 degrees, chosen to give S-shapes.
- **Limit:** for a field that dominates the disc's own, up-down symmetry comes back (Sec. 5, citing Milgrom 1986, ApJ 302, 617; not opened). The bowl needs a weak or middling field.
- At 45 degrees the warp is weaker on the side that attracts (Sec. 5).

**Gap for the draft:** no published AQUAL number exists for the direction or size of the bowl. Banik et al. is QUMOND; Brada and Milgrom give no direction; Chae and Milgrom 2022 solve AQUAL discs with the field along the axis but report only accelerations in the midplane. The AQUAL forecast is therefore the draft's own and has to be shown, with Banik et al.'s M33 case as the outside check.

## 4. Closest papers and how each differs

| Paper | What was done | How it differs |
|---|---|---|
| Desmond and Ferreira 2026, 2610.24618 | w1 of 3,968 SDSS discs against the pull of surrounding matter; null | force on dark matter only; bend set by the halo; no MOND. **Closest of all** |
| Desmond and Ferreira 2020, PRD 102, 104060, 2009.08743 | 4,149 discs, screened force; null. Says the 2018 signal came from fewer than 10 galaxies with extreme measured warps or offsets in unusually strong fields (Sec. I) | same; no MOND |
| Desmond, Ferreira, Lavaux, Jasche 2018, PRD 98, 083010, 1807.11742 | CLAIMED a signal, Delta log L about 20, with discs bent away from the field (Sec. VI). Without screening: no link with the field at any range from 0.4 to 50 Mpc | claim withdrawn in 2020. Same sense as MOND's bend, so mention it |
| Vikram, Cabre, Jain, VanderPlas 2013, JCAP 08, 020, 1303.0295 | U-shaped warps in 495 SDSS discs, screened against unscreened; no difference (Sec. 5) | compares amounts, not direction against a computed field; no MOND |
| Jain and VanderPlas 2011, JCAP 10, 032, 1106.0065 | first forecast of a bowl along an outside force, for a fifth force | theory only |
| Pardo, Desmond, Ferreira 2019, PRD 100, 123006, 1911.04497 | 3,213 SDSS discs, warp direction against the galaxy's motion; null | tests drag on self-interacting dark matter; velocity, not field |
| Bartlett, Desmond, Ferreira 2021, PRD 103, 123502, 2103.10356 | U-warps in the Horizon-AGN simulation behave as random noise | simulation; the useful standard-cosmology control |
| Zee et al. 2022, ApJ, doi 10.3847/1538-4357/ac7462, 2208.05534 | about 8,000 SDSS discs, 1,456 U-types. U-types show no link with the nearest neighbour's tidal force; gas stripping suggested in groups | strength of the neighbour's tide, not which side it is on; no MOND |
| Zee, Jung, Paudel, Yoon 2025, 2510.18942 (preprint) | satellites stacked in the frame of the warp, 127 U-type hosts, 740 satellites (Sec. 3.1, Figs. 2 and 4) | satellites, not the net pull; no MOND. See the note below |
| Lopez-Corredoira et al. 2008, A&A, doi 10.1051/0004-6361:20078057, 0807.1006 | S and U parts of 97 SDSS discs against the direction to the void centre; 94.4 per cent, called not conclusive | tests gas inflow; no MOND |
| Wang et al. 2025, 2511.09518 and Wang et al. 2026, 2607.05507 (preprints) | 23,996 warped discs: more close neighbours; then disc plane against the tidal field | no bend direction; U and S not split in the results |
| Reshetnikov and Combes 1998, astro-ph/9806114 | 540 edge-on discs; warps commoner with companions; U-type share the same in all settings | no direction test |
| Candlish et al. 2018, MNRAS 480, 5362, 1808.05962 | AQUAL simulation of discs falling into clusters | simulation; in-plane lopsidedness, no bowl measured |
| Huang et al. 2026, A&A 715, A1, 2608.01632 | MOND simulation of a very thin disc; says the EFE may add to its mild outer warp and leaves it to later runs (Sec. 4) | no test |

**Note on Zee et al. 2025.** For U-types the frame puts both arms on the upper side (first and second quadrants). The largest excess of satellites is at 45 to 90 degrees, the side the arms bend TOWARDS; a second, weaker one lies on the other side (Fig. 4, read off the plot by eye). This is the opposite of what MOND would give if the satellites pointed along the net pull, but they are small and need not. The authors do not discuss it for MOND. Mention it, do not lean on it.

## 5. The EFE in rotation curves: claims and counter-claims

**For:**
- Chae, Lelli, Desmond, McGaugh, Li, Schombert 2020, ApJ 904, 51; **erratum ApJ 910, 81 (2021)**; 2009.11525. 11 sigma (NGC 5055) and 8 sigma (NGC 5033) in single galaxies, over 4 sigma in 153 SPARC galaxies. The erratum corrects the outside field of six galaxies; the two are no longer in exceptionally dense places, and the authors keep their conclusions.
- Chae, Desmond, Lelli, McGaugh, Schombert 2021, ApJ 921, 104; 2109.04745. Over 4 sigma; larger in dense regions.
- Chae, Lelli, Desmond, McGaugh, Schombert 2022, PRD 106, 103025; 2209.07357. 114 galaxies. **AQUAL is preferred, QUMOND is not excluded** (their conclusion says both). Fitted field 0.079 (AQUAL) and 0.103 (QUMOND) against 0.025 to 0.071 from the surrounding matter. Agreement needs the missing baryons to cluster with galaxies.
- Chae 2022, ApJ 941, 55; 2207.11069 (abstract only). Favours modified gravity over modified inertia at 6.9 sigma.
- Theory: Chae and Milgrom 2022, ApJ 928, 24; 2201.02109. The effect on rotation curves is stronger in AQUAL than in QUMOND.

**Weak, or against:**
- Paranjape and Sheth 2022, MNRAS 517, 130; 2112.00026. Large errors and an overestimated outside field (at least about 1.5 times) weaken the claim. Standard cosmology gives a similar-looking link, but of opposite sign to MOND's in their mocks.
- Desmond 2023, MNRAS 526, 3342; 2303.11314. Weak evidence for; says the effect is by no means settled. An author of the detection papers.
- Stiskalek and Desmond 2023, MNRAS 525, 6130; 2305.19978. The EFE improves the fit, but not in train-test splits; no significant evidence (Sec. 5.1).
- Sargent et al. 2025, Particles 8, 65; 2511.03839. Reanalysis; cannot confidently assess an EFE. (Title on arXiv: "On the Evidence for Violation of the Equivalence Principle in Disk Galaxies".)
- Beck 2026, 2605.27217 (preprint). Dwarfs: 2.4 sigma for no EFE if a0 is fixed, no preference if a0 is free.
- Freundlich et al. 2022, A&A 658, A26; 2109.04487. Diffuse galaxies in the Coma cluster fit MOND without the EFE and much worse with it.
- Hernandez et al. 2019 and later: cited by Desmond 2023 and by Beck 2026 as evidence against. **Not opened.**
- Same two theories, other scale: Desmond, Hees, Famaey 2024, MNRAS 530, 1781; 2401.04796 (abstract only). 8.7 sigma tension between galaxies and the Solar System field in AQUAL and QUMOND, 1.9 sigma without bulge galaxies.

No published reply from the detection authors to Paranjape and Sheth, or to Sargent et al., was found.

**How to put it fairly:** rotation curves test the strength of the field, warps test its direction. A null in warps does not cancel the rotation-curve claims; it is hard to square with AQUAL giving both. Chae et al. use one-dimensional formulas and say they leave warps out (2021, App. A).

## 6. Published arguments that the real forecast could differ from the static one

- **Moving perturber, says it matters:** Brada and Milgrom 2000, Sec. 5, point 3. The field can change during the disc's response time, so the warp would not simply follow it and may carry its past, more so at large radii. They name galaxies near cluster cores and the Magellanic Clouds.
- **Moving galaxies, says it matters little:** Banik et al. 2020, Sec. 4.5.1. The warp forms within a few turns, so today's field should do. They lean on Haghi et al. 2019, MNRAS 487, 2441 (abstract only), which is about the velocity spread of a dwarf, not a disc's bend. They still ask for a time-varying run.
- **Strong, fast change:** Candlish et al. 2018 (AQUAL), Sec. 4.1.2. Discs falling into clusters are pushed far out of balance. This concerns clusters, not field discs.
- **A passed encounter:** Banik et al. 2022, MNRAS 513, 129; 2204.09687. The Milky Way's warp direction has probably changed a lot since the M31 flyby.
- **Disc's own gravity:** Brada and Milgrom 2000, Sec. 5, point 4, expect it to matter little but say it was not checked. Banik et al. 2020, Sec. 4.4, find the opposite sign of concern: the full disc bends MORE than the point-mass formula (0.15 against 0.061 kpc). 2610.24618 finds self-gravity cuts the bend strongly for its own force.
- **Other MOND theories:** Milgrom 2023, arXiv:2310.14334. In modified inertia the EFE also depends on the ratio of outside to inside frequencies and could make satellites warp discs more than AQUAL does. A null for AQUAL does not carry over.
- **Not found:** any paper that computes the AQUAL bowl of a self-gravitating disc in a changing field. SDA1's check 1 has no published counterpart.

## 7. What the draft should change or add

1. Credit Banik et al. 2020 for the idea and Desmond and Ferreira 2026 for the measurement and for the earlier null with a similar field.
2. Say that the published forecast is QUMOND, and that the AQUAL one is new here.
3. Do not say "first" without "to our knowledge"; do not say the discs were never compared with an outside field.
4. Check that the forecast is passed through the |x|^0.5 fit behind the released w1.
5. Test M33 in Banik et al.'s setting (0.07 a0 along the axis, about 0.15 kpc at 10 kpc).
6. Discuss gas stripping as a cause of U-shapes in groups (Zee et al. 2022): it is a second effect that knows about direction.
7. Follow Banik et al.'s advice, or say why not: symmetric images only, interacting discs out, a run on mock images.

## 8. Not opened or not verified

- Milgrom 1986; Bekenstein and Milgrom 1984; Hernandez et al. 2019, 2020, 2022; Haghi et al. 2016 (rotation curves).
- Abstract only: 2207.11069, 2401.04796, 1906.03268.
- Journal pages were checked on INSPIRE, arXiv or Crossref for all entries with a volume; Zee et al. 2022 and Lopez-Corredoira et al. 2008 are given by DOI because no volume was confirmed.
- INSPIRE and Semantic Scholar miss some papers; theses, conference talks and non-English work were not searched. The Google Scholar and ADS citation lists were not opened.
- The files inside the Zenodo record were not opened; the licence and file list were read on its page.
