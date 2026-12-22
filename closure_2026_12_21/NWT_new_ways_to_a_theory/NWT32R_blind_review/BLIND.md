# NWT32R, step 1: which mass cuts the published bins? (written before NWT32's or NWT30's folder was opened)

Information only. Adopts nothing, moves no gate word. kappa = 1/2, 5.41 and L* are FITTED. Footings are never pooled.

**How blind this was.** The folders NWT32_random_points and NWT30_* were not opened. The claim itself, its size (0.095 dex)
and its regraded numbers were in the brief, and one-line summaries of NWT32 were visible in the list of recent commits.
Everything below comes from the papers, the released files, the catalogues on disk and older lanes (KRR1, ISO1, EMR1, IMF1, FN4c).

Scripts: `r32_blind.py` (`.out`, `.json`), `r32_offset.py` (`.out`). M* = stellar mass, M_gal = stars + cold gas, both with h = 0.7.

## Answer in one paragraph

The published bins are cut in **MASS_BEST + the galaxy's own flux scale + 0.056 dex**, not in the repo's MASS_MED + 0.15.
For the gate's own lenses the first is **0.099 dex** larger in the median. So the gate cuts in a light mass and then pulls
with a mass 0.095 dex heavier, while the published profile was cut and labelled in the heavier one from the start. The gate's
lenses are therefore **0.08 to 0.09 dex too heavy for their bins**. A second addition in the same corner of the gate, +0.15 dex for
early types, is not in the paper either and brings the total to 0.12 to 0.20 dex.

## (a) Where the 0.095 dex comes from

- First lane: **EMR1** (2026-11-20, `closure_2026_11_20/EMR1_early_type_mass_red_team`), part A. It matched KiDS-bright galaxies
  to GAMA DR4 (GKV catalogue, total light, two fields) and found GAMA minus (MASS_MED + 0.15) = +0.095 for early types and
  +0.086 for late types. EMR1 called it a difference of mass scale between two teams' catalogues, not a calibration to truth.
- **KRR1** (2026-11-24, frozen criteria, item (c)) took it over as "GAMA scale": +0.095 dex for all types, on lens, neighbour and
  host, plus +0.15 for early types as the middle of a literature bracket for a heavier mix of small stars. ISO1 and all
  later G11a lanes run that corner ("CENTRAL").
- What it corrects: MASS_MED + 0.15 is a KiDS mass with a **rounded** correction from the small GAaP aperture to total light (the June 2026
  lens script chose 0.15 as a typical value). The 0.095 is what is still missing to GAMA's total-light scale: a flux scale larger than 0.15, best against median, and
  the KiDS to GAMA offset. It is a stellar-mass zero point. It is not gas and not a property of the bins.

## (b) Which mass the paper uses

Brouwer et al. 2021, section 3.3, footnote 10, sections 4.3 and 5.1; Bilicki et al. 2021, section 4 and appendix C.

| question | answer |
|---|---|
| LePhare output | MASS_BEST (both papers say to use it, not MASS_MED) |
| GAaP to total light | yes, galaxy by galaxy: + (MAG_GAAP_r - MAG_AUTO_CALIB) / 2.5 |
| offset to GAMA | yes: the KiDS masses came out 0.056 dex below GAMA's and were normalised to GAMA's mean |
| units | h = 0.7 (h70^-2 Msun) |
| stars | Bruzual and Charlot 2003, Chabrier 2003 mix of star masses |
| added for the pull | cold gas only: log f = -0.69 log M* + 6.63, on the same mass. Hot gas only in a side test |
| their own error | 0.12 dex per galaxy (up to 0.29), and 0.2 dex common to all |

The released files say the same without the text. The first column of the covariance files of Fig. 3 and Fig. 9 is named `logmstar_GL_min`,
and in the authors' public code `logmstar_GL` is log M* + 0.056.

## (c) The test with data

I rebuilt the isolated list with the authors' recipe under each mass and compared five published things: the number of lenses,
two mean masses, the mean M_gal per bin, and the **share of lensing weight per bin** in the released files (column wk2, which
nobody had to write in a text).

| mass that cuts the bins | lenses | log<M*> | log<M_gal> | all galaxies, log<M*> | weight share per bin | misfit of shares (dex) |
|---|---|---|---|---|---|---|
| **published** | **259,383** | **10.61** | **10.69** | **10.77** | **0.402 0.218 0.191 0.189** | |
| MED + 0.15 (gate's cut) | 275,756 | 10.54 | 10.62 | 10.59 | 0.512 0.214 0.157 0.118 | 0.124 |
| MED + 0.245 | 257,424 | 10.58 | 10.66 | 10.68 | 0.483 0.206 0.166 0.145 | 0.078 |
| BEST | 326,987 | 10.53 | 10.61 | 10.50 | 0.479 0.256 0.168 0.097 | 0.156 |
| BEST + flux scale | 276,501 | 10.60 | 10.68 | 10.71 | 0.410 0.225 0.190 0.176 | 0.018 |
| **BEST + flux scale + 0.056** | **259,104** | **10.613** | **10.688** | **10.768** | **0.395 0.218 0.193 0.194** | **0.007** |
| BEST + flux scale + 0.095 | 246,287 | 10.62 | 10.70 | 10.81 | 0.387 0.213 0.194 0.206 | 0.021 |

- **The text's definition fits all five, to 0.1 per cent in number and 0.003 dex in mass.** Leaving the constant free, the number of lenses
  asks for +0.055 and the weight shares for +0.040. The gate's cut is 6 per cent off in number and 0.18 dex off in the
  mean mass of all galaxies. This is firm.
- **The mass that made the authors' pull can be read from the released files alone.** Each g_bar bin of Fig. 9 covers an area proportional to
  M_gal, so its weight, divided by the weight per area in Fig. 3, gives the mean M_gal used: 10.106, 10.566, 10.775, 10.953 (spread 0.002 or less).
  My rebuilt list gives 10.110, 10.567, 10.776, 10.954. Nothing beyond stars + cold gas on the 0.056 scale was added; an extra 0.095 is excluded.
- Mean M_gal per bin: published 10.14 10.57 10.78 10.96, rebuilt 10.13 10.57 10.78 10.96. **The gate pulls with 10.23 10.66 10.87 11.04** after the
  0.095, and with **10.26 10.74 10.97 11.16** after the early-type addition too.
  Without either it has 10.14 10.57 10.77 10.95, which is the published row.
- Lens by lens, published mass minus the gate's cutting mass: median +0.099 (16 to 84 per cent: +0.035 to +0.171); early +0.081, late +0.117. Of the
  gate's lenses in bins 2 to 4, 38 to 47 per cent sit in a heavier published bin or above the 1e11 cut.
- The gate's list also drops the galaxies without a MASS_MED (24 per cent of the published-style list). Mean photo-z per bin, rebuilt: 0.215 0.263
  0.294 0.323. The paper prints no redshift or number per bin, so those two cannot be compared directly; the weight shares stand in for them.

## (d) So which mass where?

1. **Cut:** BEST + flux scale + 0.056. Nothing else reproduces the published sample.
2. **Pull:** the same mass plus the paper's cold gas. No further 0.095.
3. **Is the 0.095 right?** Its size is right for what it was measured on: the gate's own cutting mass does sit about 0.1 dex below GAMA. It is wrong
   where it is used, because the published bins are already on GAMA's scale. Direct check: GAMA DR4 minus the published mass is
   **+0.003 dex** in the median (60,030 galaxies, scatter 0.17). Shift the cut and the pull together, or shift neither.
4. **Per bin** the GAMA masses of isolated lenses differ from the published ones by +0.10, +0.03, 0.00, -0.02 dex in mean M_gal. Only the lightest bin asks for more.
5. **Uncertainty.** The authors quote 0.2 dex common to all masses; two catalogues with the same assumptions about stars agree here to 0.03 dex in bins 2 to 4 and
   0.1 dex in bin 1; a heavier mix of small stars in early types could add 0.1 to 0.2 dex. So the honest range is 0.1 to 0.2 dex, **as large as or larger than this
   shift**. But the shift is not a draw from that range: it is a bookkeeping mismatch between cut and pull. It should be removed from the
   middle value, and the range should then be stated around it.

## Limits

- The GAaP r magnitude is not in the bright files. It was rebuilt from LePhare's own output, with FN4c's calibration (+0.0441 mag, measured on 45,672 galaxies
  near the faint limit, scatter 0.012 dex). I did not repeat that calibration.
- The weight per lens against redshift comes from KSY1's sums over the gate's own lens list.
- The +0.056 in the authors' code was read through a web reader, not run. FN4c had read the same line on its own.
