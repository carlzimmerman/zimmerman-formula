# VKZ1: HI flaring as a K_z separator (exact AQUAL field vs a GR halo fitted to the same rotation curve). Stage 1 word: NOT EVALUABLE (1 usable galaxy of the 5 the gate needs)

kappa = 1/2 FITTED. Form B, rule 6 and P9 stay ADOPTED. Adopts nothing. A GR halo would only be a comparison model.
Criteria: `VKZ1_STAGE1_CRITERIA.md` (c2d636d9cb), committed alone before any audit result. Stages 2 and 3 were not
opened: the frozen gate (>= 5 usable galaxies) stops the lane at stage 1. No K_z, hydrostatic solve or grade was run.

## Why

Neon proposed the test: same V_rot, different K_z. AQUAL's phantom disc lies in the plane with the baryons, while a
GR halo is round or mildly oblate. CFG574 (Milky Way) showed that the flaring SHAPE alone is degenerate with
sigma_HI: every model fits once sigma is free, and the models differ only in the sigma they need (RM 6.8-7.0, PD
9.0-9.3 km/s). So a usable galaxy needs a measured h_HI(R) AND an independently measured sigma_HI (U1-U5).

## Audit (literature look-up by a subagent; the counted rows re-checked here against the source text)

Every row is labelled GEOMETRIC (thickness fitted to the HI cube) or MODEL-DERIVED (thickness computed from
hydrostatic equilibrium in an assumed potential: excluded as circular).

| galaxy | source | h_HI(R) | sigma_HI | RC / baryons | machine-readable | SPARC | word |
|---|---|---|---|---|---|---|---|
| NGC 5907 | Allaert+2015 A&A 582 A18 (arXiv 1507.03095) | GEOMETRIC (TiRiFiC). F model: sech^2 0.5 kpc to R = 4.2 kpc, rising linearly to 1.6 kpc at 32.7 kpc (Sect. 4.6 text, checked here); per-ring values in Fig. 29 only | 13.3 +- 3.0 km/s, constant, fitted jointly from the same cube (Table 3, checked here) | SPARC | flare law in text, sigma in table | yes | **USABLE**, with caveats: strong warp, interaction, Yim 2014's thickness is ~1.4-2x thinner, and 13.3 km/s may include non-thermal motion |
| UGC 7321 | Matthews & Wood 2003 ApJ 593 721; sigma 7-9 km/s quoted in Banerjee+2010 | GEOMETRIC, Gaussian law in text, no errors | the model ASSUMED 7 km/s (checked here); measured sigma(R) is in O'Brien III figures only | RC and Sigma_HI figures only | partial | no | not usable (U3, U4, U5) |
| UGC 7321, ESO 274-G001, ESO 115-G021, ESO 138-G014, ESO 146-G014, IC 2531, IC 5249, IC 5052 | O'Brien+2010 I-IV (A&A 515 A60-A63); Peters+2017 MNRAS 464 | GEOMETRIC FWHM_z(R) | measured sigma(R) (joint fit; Peters: 3 galaxies) | figures | **FIGURE ONLY** (no data tables; no VizieR catalogue found) | no | not usable (U5) |
| NGC 4244 | Olling 1996a, b | GEOMETRIC, endpoints in text only | 8.5 +- 1 km/s (abstract); sigma(R) in a figure | figures | no | no | not usable |
| NGC 4013 | Zschaechner & Rand 2015; Yim+2020 | GEOMETRIC, endpoints in text | a model parameter, not measured (15 / 8 km/s) | SPARC | partial | yes | not usable (U2) |
| NGC 891, NGC 4157, NGC 4565 | Yim+2011, 2014 (Table 3) | GEOMETRIC, linear laws in a table | DERIVED from Poisson / hydrostatics (circular); Oosterloo 2007 assumes 8 km/s | SPARC (891, 4157) | yes | 891, 4157 | not usable (U2) |
| NGC 4217, IC 2531, NGC 973, UGC 4277, NGC 5529 | Allaert+2015 | constant h only; flare "not required", ill constrained | Table 3 | NGC 4217 in SPARC | sigma only | 4217 | not usable (no flaring measured) |
| FGC 1440, FGC 2366, IC 2233 | Aditya thesis; Banerjee & Bapat 2017 | unverified | fitted to the heights (tuned) | - | - | no | not usable (U2) |
| THINGS / FIGGS galaxies | Bacchini+2019 A&A 622 A64; Patra | **MODEL-DERIVED** (hydrostatic in Newton + halo) | measured (3DBarolo) | - | - | some | excluded (U1, circular) |

**Count: 1 usable (NGC 5907). The gate needs 5. Word: NOT EVALUABLE.**

## Prior art (no published MOND/QUMOND fit of measured HI flaring in an external edge-on galaxy was found)

- Sanchez-Salcedo, Saha & Narayan 2008 MNRAS 385 1585: MOND HI scale height for the Milky Way. They report a good fit beyond 17 kpc at constant sigma ~ 9 km/s, with the inner disc needing a higher sigma. CFG574 gives the same picture: the phantom disc needs about 9 km/s.
- Milgrom 2001: an analytic estimate that the phantom disc accounts for Olling's flattened NGC 4244 halo (q ~ 0.2) and keeps superthin discs thin. Not a fit.
- Angus+2015: MOND against DiskMass STELLAR vertical dispersions, not HI.

## What would decide it

1. **Digitise the O'Brien III and Peters III figures** (measured FWHM_z(R) and sigma(R) for about 8 superthins), plus their rotation curves and Sigma profiles. This needs an owner go: the frozen U5 does not count figure-only values. All of these galaxies are outside SPARC.
2. Ask the authors (van der Kruit / Peters / Allaert) for their ring tables.
3. New edge-on HI cubes (MeerKAT, ASKAP WALLABY, or deep VLA of SPARC edge-ons) modelled with thickness and dispersion free.

Notes for a future stage 2 (from a sibling session's guardrail, recorded but not frozen):
- Include an effective-sigma nuisance for non-thermal (magnetic + cosmic-ray) pressure, or state it as a systematic the test does not cover.
- The power check must include oblate GR halos (q = 0.5-0.7), which narrow the K_z gap against AQUAL.
- A cheap fact for sizing: in the outer deep-MOND disc, AQUAL's K_z near the plane is ~ nu(g_R / a0) x 2 pi G Sigma_b and flat in z, while a round halo's grows ~ (V_h^2 / R^2) z. The predicted heights should differ by a factor of order 2, so the test has power in principle if sigma is known to ~ 20 %.

## Provenance

Nothing was downloaded into the repo. The subagent read the arXiv full texts (1507.03095, astro-ph/0305402,
1003.3109/3110, 1408.5905, 1608.05559, 1605.08209, astro-ph/9605110-1, 0712.0816 and others). It probed VizieR
(CfA mirror) for J/A+A/515/A60, A62, A63, J/MNRAS/464/32, J/AJ/148/127, J/A+A/622/A64 and J/A+A/641/A70; all came
back "not found". The control query, SPARC J/AJ/152/157, was found. Re-checked here from the source text: NGC 5907's
flare law (Allaert Sect. 4.6), its Table 3 sigma (13.3 +- 3.0) and Matthews & Wood's assumed 7 km/s.
Correction to the brief: Matthews & Wood 2003 is ApJ 593, 721, not AJ 125, 2996.
