# SDC1: dark column at the transition on SPARC (adopts nothing)

Question: is the pasted "Sigma_EQN1 = a0/(2 pi G) = 106.9 Msun/pc^2 dark-core attractor" what SPARC shows, or the record
law's own value? Criteria frozen first (SDC1_CRITERIA.md); departures D-pre (before any SPARC number) and D1 (mutation path
only, post result).

## By hand (exact)
At the radius where enclosed g_bar = a0, the record's law gives a dark column (nu(1) - 1) a0/(pi G) with nu(1) = 1/(1 - 1/e),
i.e. 1.16395 x a0/(2 pi G). The one half of H037 (hy4_push) is mu_2's, not the law's. Lean certifies 1.1637 < ratio < 1.1641.

## SPARC (175 files; r_t = outermost crossing of g_bar = a0; Sigma = (g_obs - g_bar)/(pi G) there)

| footing | Upsilon | used | median log10 Sigma | SE | law | a0/2piG | word |
|---|---|---|---|---|---|---|---|
| canonical a0 = 9.3603e-11 | 0.5 / 0.7 (record) | 54 | 2.191 | 0.040 | 2.095 | 2.029 | LAW PREFERRED |
| canonical | 1 / 1 (bracket) | 43 | 1.652 | 0.071 | 2.095 | 2.029 | a0/2piG PREFERRED |
| alt a0 = 1.1312e-10 | 0.5 / 0.7 | 49 | 2.184 | 0.073 | 2.177 | 2.111 | NOT DECIDED |
| alt | 1 / 1 | 35 | 1.627 | 0.110 | 2.177 | 2.111 | a0/2piG PREFERRED |

Footing words (both Upsilon versions must agree): canonical NOT DECIDED (UPSILON); alt NOT DECIDED (UPSILON).

Information (no word): about 110 of 175 galaxies never reach g_bar = a0 and are not used. Scatter (1.4826 MAD) is 0.23 / 0.28 dex
on the record's Upsilon (0.41 / 0.57 at Upsilon = 1), so the column is not a tight attractor at r_t. Spearman rho of
log Sigma against log M_bar(<r_t) is -0.03 / 0.11 (no mass trend). On the record's Upsilon, the canonical median sits
0.16 dex (4 SE) above a0/2piG and 0.10 dex (2.4 SE) above the law; the alt median sits on the law (0.007 dex).
At Upsilon = 1 the baryons overshoot (21 / 30 galaxies have negative Sigma) and both values miss by more than 0.37 dex.

Mutation (V_obs := V_bar): every Sigma zero, NO WORD everywhere. Lean: SDC1.lean exit 0, SDC1_MUTATE.lean exit 1.
Files: sdc1.py, sdc1.out, sdc1_MUTATE.out, SDC1.lean, SDC1_MUTATE.lean and their outputs, departures.
Not covered: disk (non-spherical) geometry, distance and inclination errors, the H033 total-mass recipe.

## D2 (post result): the standing law, not the RAR kernel
The criteria above named the RAR kernel 1/(1 - exp(-sqrt y)) as the record's law. The standing law is g^2/(a0 + g) = g_N
(nu(1) = golden ratio), whose column is (sqrt 5 - 1) a0/(2 pi G) = 1.236 x a0/(2 pi G): log10 2.121 (canonical) / 2.203 (alt).
Same SPARC medians. Words: canonical PRIMARY LAW PREFERRED (0.071 above the law, 0.163 = 4 SE above a0/2piG), alt PRIMARY
NOT DECIDED (0.019 below the law); BRACKET a0/2piG PREFERRED on both; footing words NOT DECIDED (UPSILON), as before.
Files: SDC1_DEPARTURE_D2_POST_RESULT.md, sdc1_simple.out, sdc1_simple_MUTATE.out, SDC1_D2.lean (exit 0), SDC1_D2_MUTATE.lean (exit 1).
