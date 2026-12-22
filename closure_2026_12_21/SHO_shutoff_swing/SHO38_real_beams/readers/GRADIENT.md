# Radial gradient of the stellar M/L at 3.6 micron in discs

Unit: dex per disc scale length (dex/h). **Sign: positive = higher M/L further in.** Read 2026-12-21 through a web reader that returns extracts, not page images; figures could not be read. "Part" = the reader stopped before the end of the page. [C] = computed here.

## Recommendation

| Discs, bulge excluded | Centre | Half-range, one galaxy (about 2/3) | Uncertainty of the sample mean |
|---|---|---|---|
| **All (use this)** | **+0.03** | **0.05** | **0.025** |
| Early spirals | +0.03 | 0.05 | 0.03 |
| Late spirals | +0.03 | 0.05 | 0.03 |
| Dwarfs, irregulars | -0.01 | 0.05 | 0.03 |

These are judgements drawn from the rows below, not a fit. No source gives this number directly at 3.6 micron for a large sample. Early and late spirals carry the same value because no source read separates them at 3.6 micron.

**One galaxy, 0.05.** The two mass-map sets below scatter by 0.066 each (0.035 without NGC 300 in the first), and the THINGS discs by 0.04 to 0.05. The published B-K range maps to about -0.02 to +0.18, also a spread near 0.05 if it spans about two sigma each way. Measurement error is included, so the true spread may be smaller.

**Mean, 0.025.** Scatter alone would give 0.05/sqrt(150) = 0.004, which is not the real limit. The routes disagree on the mean, from about 0 (mass maps) to about +0.055 (colours), because of the shared colour-to-M/L relation, dust and metallicity. That error is common to all galaxies and does not average down; +0.03 +- 0.025 spans both ends.

## 1. Direct determinations

| Source | What it gives | dex/h |
|---|---|---|
| Casasola+ 2017, Tables 5, 6 (part), [1] | Scale lengths of 3.6 micron light and of stellar mass, disc fits. M/L per pixel from g-i, 10 galaxies. Gradient = 0.434 (h_light/h_mass - 1) | +0.007, sd 0.066, error 0.021 [C] |
| Same, M/L from [3.6]-[4.5] | 18 galaxies; paper's mean ratio h_mass/h_light 1.06 +- 0.07 (Table 7) | -0.008, sd 0.066, error 0.016; without NGC 300 +0.006, sd 0.035 [C] |
| de Blok+ 2008 (THINGS), Sec. 5.2, 6 (part), [2] | 3.6 micron M/L from J-K. Inner to outer: N2403 0.6-0.3, N2841 0.8-0.5, N2903 0.75-0.4, N2976 0.75-0.3, N3521 1-0.6, N3621 0.8-0.4, N5055 1-0.5, N7793 0.5-0.25, N4736 0.7-0.6; none in N925, N3031, N6946, DDO 154; N3198 set to zero here. N7331 (steep) left out: disc end values not found | mean fall 0.17 dex, sd 0.15. Over an ASSUMED 3 to 4 h: +0.056 to +0.042, sd 0.05 to 0.04 [C] |
| Portinari & Salucci 2010, Sec. 2.2 (whole page), [3] | Chemical-evolution MODEL: M/L_K falls about 40% from 1 to 4 h_I | +0.074 at K [C], upper end |
| Ge+ 2021, Sec. 3.1, abstract (whole page), [4] | MaNGA, r band, all types: d log(M/L)/d log R = -0.2 to -0.15 above 1e11 Msun, flat near 1e10, +0.1 near 1e9 | At R_e = 1.68 h: +0.05 to +0.04, 0, -0.026 in **r**; smaller expected at 3.6 [C] |
| Meidt+ 2014 (whole page), [5] | Argues M/L at 3.6 micron is fairly flat inside discs, as age and metallicity effects offset | about 0, no number |
| Garcia-Benito+ 2019, Sec. 4.2 (part), [6] | CALIFA optical bands only: M/L falls outwards, steepest in Sbc; values only in figures | not found |
| MIGHTEE-HI 2025, 19 galaxies [7]; 2026 with LADUMA, 130 galaxies [8] (parts) | K-band M/L higher in the centre, flattening outside | no number |

Caution on the THINGS row: its J-K relation (slope 1.43) is steep, and the inner values can include some central light. The Casasola fits skip the inner disc, where gradients are steeper, so they may read low for the whole disc.

## 2. Colour chain

1. Colour gradient: B-K gets bluer by about 0.25 mag/h (Portinari & Salucci Sec. 3 [3], reading Fig. 2 of de Jong 1996; no error given). Single galaxies run from about +0.1 to -0.8 mag/h (de Jong 1996 IV, Sec. 4 [9], part).
2. Slope at K: 0.652 with B-V and 0.314 with V-K (Bell & de Jong 2001, Table 1 [10], part). For B-K: 1/(1/0.652 + 1/0.314) = 0.212 dex/mag [C].
3. K to 3.6 micron: M/L(3.6) = 0.92 M/L(K) - 0.05 ([2], Eq. 5), which steepens log M/L by about 1.08 [C].

**0.25 x 0.212 x 1.08 = +0.057 dex/h.** Any dust reddening of the inner disc lowers it.

The slope is the soft spot. At 3.6 micron with B-V it is -0.04, +0.39, +0.77 or +1.17 dex/mag for four population models (McGaugh & Schombert 2014, Table 5 [11], whole page). With [3.6]-[4.5] even the sign differs: +3.98 in Meidt+ 2014 [5] against -0.34 in Querejeta+ 2015, Eq. 7 [12], which also quotes -0.74 for Eskew+ 2012 (not opened). Schombert+ 2019 (Sec. 6.3 [13]) has M/L flat at about 0.45 up to V-[3.6] of about 2.8, then rising: blue discs would show almost no gradient.

Check by populations: Bell & de Jong 2000 (Sec. 4.3 [14], part) find mean gradients of -0.79 +- 0.08 Gyr/h and -0.14 +- 0.02 dex/h, 121 galaxies. Younger outskirts lower M/L outwards, lower metallicity raises M/L_K. De Jong's example (12 Gyr solar inside, 8 Gyr and -0.5 dex outside) changes M/L_K by only a factor 0.91 (Table 3 [9]), so the chain may be too high.

## 3. By type

- **Early spirals:** Bell & de Jong 2000 find smaller age gradients in earlier types; Ge+ 2021 find steeper M/L gradients at high mass. These pull opposite ways, so no separate value.
- **Late spirals:** most of the evidence above. Taylor+ 2005 (Sec. 4.1 [15], whole page) give median outer U-R slopes per effective radius of -0.11 +- 0.06 for Sc but +0.25 +- 0.07 (redder outwards) for Sd-Im.
- **Dwarfs:** often reversed. Taylor+ 2005: irregulars +0.27 +- 0.07. Herrmann+ 2016 (Table 3 [16]): single-exponential dwarfs redden outwards in B-V by 0.047 +- 0.030; the table labels this per kpc although radii are scaled by h. Taken per h, with slope 0.776 +- 0.367 at 3.6 micron (Herrmann+ 2017, Table 1 [17]): -0.047 x 0.776 = **-0.036 dex/h** [C]. Other dwarf classes go bluer, flat or U-shaped, and DDO 154 shows none, hence -0.01.

## Not found, or not used

MacArthur+ 2004 (astro-ph/0401437, part): gradients by type only in figures. Munoz-Mateos+ 2007 (astro-ph/0612017): mean gradient not found as a number; it holds M/L_K constant. Schombert+ 2022 (2202.02290): no radial gradient. Gonzalez Delgado+ 2015, Zibetti+ 2009, Munoz-Mateos+ 2009: not opened. No MEMORY values used.

## Links

Prefix ar5iv.labs.arxiv.org/html/ unless given in full: [1] 1706.05351, [2] 0810.2100, [3] 0904.4098, [4] 2108.05487, [5] 1402.5210, [6] 1811.08431, [7] https://arxiv.org/html/2504.20857, [8] https://arxiv.org/html/2608.03576, [9] astro-ph/9604010, [10] astro-ph/0011493, [11] 1407.1839, [12] 1410.0009, [13] https://academic.oup.com/mnras/article/483/2/1496/5222673 (read in two parts), [14] astro-ph/9909402, [15] astro-ph/0506122, [16] 1606.00867, [17] 1701.00144.
