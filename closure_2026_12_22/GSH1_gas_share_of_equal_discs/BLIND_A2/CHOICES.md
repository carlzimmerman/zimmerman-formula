# Choices the rules leave open (written before any real slope was computed)

Seen before writing: sample counts and radii only (130 Apertif + 32 WALLABY pass every cut), and the ratio gas-from-profile / catalogue gas (0.90 Apertif, 1.04 WALLABY). No speed set beside a forecast.

1. Atlas light: mag_sb26 minus extinction; "broken light" = |log10(flux inside 26 / total flux)| >= 0.15. Apertif needs a known atlas redshift within 600 km/s; WALLABY accepts a missing one. SPARC names are taken out of both surveys (all listed names).
2. WALLABY: newest data release, then newest team release; "unique" = one atlas galaxy within 60 arcsec with a fitting redshift; vrot as given (no pressure term, none listed); face-on hydrogen sd_fo_model; dist_h; tilt 35 to 80.
3. Gas disc: thin, straight lines between rings, flat inside the first ring, exponential tail outside (length from the last two rings, held to 0.1 to 0.5 of the last radius). Profile used as listed, NOT rescaled to the catalogue mass. x and mass use the catalogue mass.
4. Disc length 0.53245 r_sma50 in arcsec. Inside = rings with Rd <= r <= r_last/2, median of their misses. Windows keep the nominal Rd when sizes are shifted.
5. Bins of mass with fixed edges 9.0, 9.5, ...; e5 9.0, 9.25, ...; bins with fewer than 5 galaxies are left out in all runs.
6. Fit: d = level(bin) + s x, Huber weights (k = 1.5, MAD scale), no weights by listed errors.
7. Redrawing: 1000 bootstrap samples of galaxies, standard deviation (half of 16-84 range quoted beside it). Shifts: star mass +-0.10, gas +-0.04, size +-0.05 dex, half the difference of the two slopes each; x, mass and bins move too. Plus 0.003. In quadrature.
8. e1: Rd <= r <= 3 Rd, last ring never counted as inside. e3: each galaxy's first listed ring is struck out. e7: edge = last ring but one, inside rings unchanged. e8: r >= 1.5 Rd.
9. Smearing rule ("halves"): read as |slope| in e3 or e8 <= half of the main |slope| -> NOT EVALUABLE.
10. Halo tied to stars: Moster 2013 z=0 inverted, (1-0.157) M200 as NFW, Dutton & Maccio 2014 c200, H0 70, no contraction, cap 10^14. Halo tied to ordinary mass: the same relation, but read at the star mass a galaxy with the USUAL gas share would have at that total ordinary mass; so at fixed mass the halo ignores x.
11. Own extra looks (not voting): weights by listed errors, no size window change, D errors, smearing/bulge/warp covariates.
12. Made-up speeds: real layout is the truth; the catalogue seen by the program gets star mass noise 0.15 (also tried 0), gas 0.05, size 0.08, listed distance error, listed speed error (>= 3.3 km/s) and 0.05 dex own scatter in d. Planted slope acts on the last ring only.

Plan step done before the real run: see plan_canonical.out and plan_alt.out (300 made-up samples each).
