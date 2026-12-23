# XCP1 blind repeat: result

Written 2026-12-23 from the frozen page alone. Information only; adopts nothing; no gate word moves. kappa = 1/2, 5.41 and L* are FITTED. No footing enters.

**ln S' = +0.165 +- 0.093 (chance), E = 0.132, so 1.25 E. S' = 1.18. Words: CANNOT TELL, and OPEN for PRH1's gap.**
w = 0.15, from 0.02 to 0.35 at ln S' -+ E.

The first word hangs on E, not on the size of the gap: ln S' is below 2 E, but E is above the page's line of 0.12.

## Twins, before the sky was read

| | UniverseMachine | TNG300 |
|---|---|---|
| S0 | 1.001 +- 0.021 | 1.030 +- 0.029 |
| planted 1.0, 30 noisy skies, over S0 | 1.000 +- 0.008 | 1.001 +- 0.007 |
| planted 0.7, 30 noisy skies, over S0 | 0.711 +- 0.007 | 0.711 +- 0.007 |
| light mass / X-ray mass | 0.926 +- 0.015 | 0.961 +- 0.015 |
| spread of speeds / V200X at 0.5 R200X | 0.593 +- 0.007 | 0.597 +- 0.008 |

S0 = 1.015, box error 0.022.

## Sky (268 clusters used of 447: 108 KiDS, 160 DECADE; 131 have no galaxy with a measured redshift)

- S = 1.197 +- 0.112.
- KiDS alone ln S' = +0.064 +- 0.111. DECADE alone +0.287 +- 0.176. Same sign.
- Light mass / X-ray mass 0.774 +- 0.090, which is 0.82 +- 0.12 of the twins.
- Spread of speeds 0.645 +- 0.026 V200X, which is 1.08 +- 0.04 of the twins. Both sides are off by a little, in opposite directions.

Checks: (1) cross signal chi2 4.5 for 10, p 0.92, met. (2) random points 0.28 of the light's error, line one third, met narrowly. (3) NFW fit chi2 5.2 for 6, p 0.52, met. (4) KiDS and DECADE 1.1 errors apart, met.

## Variants (each E uses the main box error)

| variant | ln S' | chance |
|---|---|---|
| light from 0.35 | +0.174 | 0.091 |
| light to 1.0 | +0.183 | 0.102 |
| concentration free by 0.30 dex | +0.154 | 0.095 |
| speeds inside 0.7 | +0.196 | 0.104 |
| third source bins left out | +0.220 | 0.103 |
| surplus of sources corrected (see doubt 3) | +0.092 | 0.094 |
| at least 15 galaxies | +0.144 | 0.100 |
| no redshifts from colours | +0.152 | 0.102 |
| lighter half / heavier half | +0.107 / +0.211 | 0.179 / 0.133 |
| redshift below / above 0.15 | +0.266 / +0.079 | 0.141 / 0.113 |
| UniverseMachine alone / TNG300 alone | +0.179 / +0.151 | 0.093 |

Every one reads CANNOT TELL and OPEN, so not FRAGILE by the page's rule.

## Doubts and gaps in the frozen page

1. **Largest: the width of the lognormal mixture.** The page does not say whether it is free, nor whether sqrt(S) scales the mixture's root mean square or its middle. I left it free and scaled the root mean square. The sky wants a wider mixture (0.32) than the twins (0.19). With the width held at 0.25 on both, ln S' falls to +0.058 +- 0.095. The twins do not favour either choice (both recover the planted values). This one choice moves the answer by 0.11, nearly the 0.12 allowed between two programs.
2. **Chance error above the forecast** (0.093 against 0.05 to 0.07). Six other draws of the 40 groups give 0.095 to 0.127, so 0.093 is at the low end; E would be 0.13 to 0.16, always above 0.12. On noisy twins my jackknife gives 0.047 and 0.060, against true scatters of 0.03 to 0.06, so it is not inflated by much. The sky's clusters differ from each other more than the twins do: their light asks for about 0.34 of extra scatter beyond shape noise. X-ray masses with more scatter than 0.10 dex, or wrong redshifts, would do that; I did not test which.
3. My "surplus of sources" variant is crude: it multiplies by counts over random points, which also stand 1.1 to 1.2 high in the OUTER rings, so it corrects for sky depth and edges rather than members. Against the outer two rings there is no inner surplus (0.92 to 0.97). Do not lean on its +0.092.
4. The page does not give: the search range for the middle speed (I took 1,500 km/s, and 6,000 for redshifts from colours), the middle of the concentration prior (I took 4), or how rings with few sources are weighted (I weighted by sources present; plain weights give the same +0.165).
5. Equal weight for every cluster gives +0.192 +- 0.118; softer weights +0.161 +- 0.098.

## Blindness

None of the forbidden files, no git log and no memory folder was opened, and I did not see the main program's reading of the sky. What I did know beforehand: the frozen page's own S0 (0.993, 1.025) and planted 0.71, and a list of recent commit titles that came with my start-up context, one of which repeats those twin numbers. I read xcp1_units.py, xcp1_sky.py and xcp1_box.py for the formats.

The headline was read once, with nothing changed afterwards. `blind_after.py` and `blind_choices.py` were written after that reading and fit the sky again to look into doubts 1, 2, 3 and 5; they do not change the headline.

Files: blind_lib.py, blind_test.py, blind_xcp1.py (twins, sky), blind_after.py, blind_choices.py, their .out files, blind_zero.json.

# New sky (amendment A1)

Added 2026-12-23, after the first result above, which stands as written. Same program: `blind_lib.py` and `blind_xcp1.py` are unchanged (same checksums before and after); `blind_new.py` only swaps the input files and does the join. Zero points first, then the new sky once.

**New sky alone: ln S' = +0.209 +- 0.154 (chance), E = 0.183. CANNOT TELL, OPEN.**
**Join with my first reading: ln S' = +0.177 +- 0.080 (chance), E = 0.125, so 1.42 E. CANNOT TELL, OPEN.** S' = 1.19; w = 0.16, from 0.04 to 0.36 at ln S' -+ E.

**With the width of the mixture held at 0.25 the join's words change:** +0.139 +- 0.069, E = 0.118, NO DIFFERENCE and GONE. Held width is not on the frozen page's list of variants, so the page's rule does not call the join FRAGILE, but the word does hang on this choice. It also passes by a hair: the chance error would have to stay below 0.072, and ln S' below 0.15.

| | UniverseMachine | TNG300 |
|---|---|---|
| S0, new twins | 0.990 +- 0.030 | 1.045 +- 0.044 |
| S0, width held at 0.25 | 1.012 +- 0.031 | 1.061 +- 0.034 |
| planted 0.7 over S0 (scatter of one sky in ln S) | 0.701 (0.084) | 0.702 (0.079) |

- 108 of 199 clusters used. Box error 0.037 here, 0.030 in the join (mean of the two samples).
- S = 1.254 +- 0.193. Light mass 0.70 +- 0.13 of the twins, spread of speeds 1.02 +- 0.08 of the twins.
- The two readings are 0.24 chance errors apart.
- Checks: (1) cross signal p 0.48, met. (2) random points 0.20 of the light's error, met. (3) NFW fit chi2 18.1 for 6, p 0.006, met (line 0.001) but poor: the light is ragged between 0.18 and 0.33 R200X.

| variant | new sky ln S' | join ln S' | E of join |
|---|---|---|---|
| main | +0.209 +- 0.154 | +0.177 +- 0.080 | 0.125 |
| width held at 0.25 (not a frozen variant) | +0.228 +- 0.099 | +0.139 +- 0.069 | 0.118 |
| light from 0.35 | +0.227 +- 0.152 | +0.188 +- 0.078 | 0.124 |
| light to 1.0 | +0.379 +- 0.182 | +0.230 +- 0.089 | 0.131 |
| concentration free by 0.30 dex | +0.180 +- 0.161 | +0.161 +- 0.082 | 0.126 |
| speeds inside 0.7 | +0.190 +- 0.236 | +0.195 +- 0.095 | 0.135 |
| surplus of sources corrected (crude, doubt 3) | +0.141 +- 0.157 | +0.105 +- 0.081 | 0.125 |
| at least 15 galaxies | +0.175 +- 0.168 | +0.152 +- 0.086 | 0.129 |
| lighter half | +0.310 +- 0.259 | +0.172 +- 0.147 | 0.176 |
| heavier half | +0.195 +- 0.130 | +0.203 +- 0.093 | 0.133 |
| UniverseMachine alone | +0.236 +- 0.154 | +0.194 +- 0.080 | 0.125 |
| TNG300 alone | +0.182 +- 0.154 | +0.159 +- 0.080 | 0.125 |

All frozen variants read CANNOT TELL and OPEN, alone and joined.

Notes.
- On the new sky the free width comes out at 0.21, like the twins (0.22, 0.23), not at the 0.32 of the first sky. So the wide mixture of the first reading does not repeat here, and on this sky the two choices agree (+0.209 and +0.228).
- The new sky's chance error with free width (0.154) is about twice the scatter of noisy twins (0.08), as on the first sky.
- The join uses my first chance error, 0.093, which other draws of the groups put at the low end (0.095 to 0.127). A larger one would raise E further above 0.12.
- The amendment speaks of 118 clusters with 8 or more galaxies; my own middle speeds give 108.
- Above, "131 have no galaxy with a measured redshift" should read: none inside R200X and inside my search range in speed.

Blindness: for this part I had read AMENDMENT_A1.md, so I knew the main program's first reading (+0.129), but no number of the new sky. None of the files named as closed was opened, and no git log.

Files: blind_new.py, blind_new_twins.out, blind_new_sky.out, blind_new_zero.json.
