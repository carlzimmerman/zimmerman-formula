# EIM2 looked-up inputs and departures 1-2 (PRE-RESULT; committed alone before any script or re-graded number)

Source: Humphrey et al. 2006, arXiv:astro-ph/0601301, as rendered at ar5iv (the page is headed "Submitted to the
Astrophysical Journal": it is the preprint, and the published ApJ 646, 899 may differ). Read on 2026-12-07 on public
pages, anonymously, nothing downloaded to disk. Text read by an Opus web-fetch agent (almost the whole page, word for
word); figures read by the coordinating session from the page's own images, pixel by pixel in the browser.

## What the text says (VERBATIM unless marked)

- No table and no sentence gives a per-galaxy outer radius, outer annulus or number of annuli.
- Sample-wide, section 6.3: "the absence of data outside ~50-100 kpc (~0.1-0.2R_vir) therefore makes the inner
  data-points critical". Section 8.2: "We obtained detailed mass profiles for 3 galaxies and 4 group-scale systems, out
  to ~10R_eff."
- Section 4: "detailed spectral analysis and azimuthally-averaged surface brightness analysis reveals substantial hot
  gas extending beyond the edge of the S3 chip in each system." Section 3: "We extracted products from all active
  chips, excluding the S4".
- Fig. 6 caption: "The models are extrapolated out to R_vir."
- Section 6.4: "the mass data-points, especially at the innermost and outermost radii, are rather sensitive to the
  parameterized models adopted".
- NGC 4472, section 4: "NGC 4472 is known, however, to exhibit a disturbance outside ~6' [52], but mass analysis
  inside this radius should be reliable." 6' is 25.7 kpc at the paper's scale; 8 Re is 32.0 kpc. Excluding data outside
  6' was a systematics test (PARAPHRASE), so the default fit used them.
- NGC 4261, section 6.2: "we ignored temperature data-points from 15-25 kpc, which were poorly-determined and seemed
  erroneous"; section 6.3: "we ignored a deviant rho_g data-point at ~11 kpc". 8 Re is 27.2 kpc.
- Gas, section 6.1: the gas contributed "<~1% of the total gravitating matter within 100 kpc".
- Groups, section 1 and 8.3: NGC 720, 4125 and 6482 are the optically isolated "galaxies" (M_vir < 1e13 M_sun);
  NGC 1407, 4261, 4472 and 4649 are group-scale (PARAPHRASE).

## Figure reads (`eim2_inputs.csv`)

Fig. 3 (deprojected density with the model as a red histogram over the data bins) and Fig. 2 (deprojected temperature,
data as diamonds whose width is the bin and whose apex carries the centre mark). Axis calibration from the tick marks
(decade 82 to 156 px, so 1 px is 1.5 to 2.8 % in radius). Checks made before freezing: minor ticks fall where the
calibration puts them in all seven panels; in two interior bins (NGC 720, NGC 4649) the diamond apex falls at the
radius the paper's Eq. 2 gives for the bin, R = [0.5 (R_in^1.5 + R_out^1.5)]^(2/3), to 1 px.

## Departure 1 (PRE-RESULT): the outer edge is cut by the plot frame in all seven panels

The frozen R_out is "the outer edge of the outermost radial bin". In both figures the model histogram and the last
diamond run into the right edge of the plot frame in every panel, so the outer edge itself cannot be read. Replacement,
fixed here before any re-graded number:

- **FRAME** = the radius at the frame's right edge. It is a lower bound on the outer edge. **Graded R_out = FRAME**
  (it calls fewer points measured than the true edge would). This is reading B.
- **EQ2** = the outer edge solved from the paper's Eq. 2 with the last diamond's apex (Fig. 2) and the bin's inner
  edge, with a read error from moving the apex by +-1 px. Reading A uses EQ2; a point within EQ2's read error is EDGE.
- CENTRE (the apex radius) and the last bin's inner edge are printed beside.

Nothing else in the criteria changes.

## Departure 2 (PRE-RESULT, information only): gas from Humphrey et al.'s own density profiles

EIM1's coordinator check left a flag open: its hot-gas column (Babyk et al. 2018 as read) is probably ten times too
high. Fig. 3 gives these galaxies' gas density directly (axis label read as "rho (10^-25 g cm^-3)"; the exponent is
blurred in the image, and ten times either way would put NGC 4472's electron density at 1 kpc at 0.5 or 0.005 cm^-3,
against 0.05 as read). The re-grade prints one more information row, "H-gas": gas mass inside r from the Fig. 3 model
histogram (shells of constant density per bin), beside "gas as read" and "gas / 10". Not in the frozen criteria; no
word depends on it.

kappa = 1/2 FITTED. Footings never pooled. EIM1's word (NOT EVALUABLE) and G10d's word (FAILS) unchanged. Adopts
nothing.
