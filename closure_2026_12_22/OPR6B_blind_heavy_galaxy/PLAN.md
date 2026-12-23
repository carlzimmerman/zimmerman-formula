# OPR6B plan: a blind second program for OPR6 (heavy galaxies and a clock with mu_K of 2 to 6 per Mpc)

2026-12-22. Committed alone, before any number of this folder. Criteria: `../OPR6_heavy_galaxy_halo/FROZEN_CRITERIA.md` (2ac366359a), nothing else of that folder opened. Information only; adopts nothing; moves no gate word. kappa = 1/2, 5.41 and L* FITTED. Footings graded apart, never pooled.

**Seen so far:** the criteria; CLF2's criteria, result and table; NWT32R's BLIND.md and outputs; KRR1, ISO1, RGK1 programs; the released file of lens bin 3; four lines of NGC 2841's curve. No result of OPR6.

**Order:** rotation curves first and complete, then lensing. The criteria want all mocks before any A. I split them: curve mocks before A, lensing and joint mocks before the real lensing profile (they use only s, never A). Logged as a departure.

## How each step is done, and what differs
1. **Halo.** One shot from far outside inward: start at k r = 25 with the linear tail -C exp(-k r)/r, integrate H and Xi in ln r down to R_3, switch to F = r^2 g^2/(1+g) with the same pull, go on to 1e-4 R_3; C is the root of F(0) = G M_b. CLF2 shot from the centre and used Newton's method on a grid. Known answers: section 2's table to 0.02; mu_K = 1e-3 returns the law to 1e-4.
2. **Curves.** Residuals in km/s, whitened with C = diag(errV^2) + (Vobs cot i e_i)^2, e_i in radians, fully common. Least squares over A, log10 Yd, log10 Yb, distance factor. V^2 below 1 is set to 1. Four starts of A.
3. **Lensing.** Shells with closed-form ring integrals (no grid in R): the integral of [1 - sqrt(1 - x^2)]/x is ln(1+s) - s - ln 2 + 1, s = sqrt(1 - x^2). ESD tabulated in d by 0.01, splined; least over d by fine grid and refinement.
4. **Arm N.** My own projection: neighbours spread evenly in area over each distance bin (the gate puts them at one radius), ring fractions by arccos.

## Readings where the criteria leave a choice
- Curvature: second derivative of chi2/2 in all fitted numbers at the minimum, inverted (nuisances marginal). chi2 in the rescaling includes the prior terms; n = points used.
- The same points at every mu_K. M_b, R_3 and N stay at the catalogue distance. No bulge light, no Yb.
- Curve mocks: one common normal deviate for all mu_K; planted 2.5 has mean A = the size of dV2(2.5) over dV2(mu_K), weighted over galaxies.
- Arms N and E: added ESD worked out at the bin's mass with d = 0 and held fixed while d moves. Neighbours at their catalogued baryonic mass, no shift, in every mass definition; lens mass weights as the gate's. All neighbours carry halos, near ones too.
- Arm E: M_b [M3(r) - M3(R_3)] for r > R_3, layout at z 0.3, linear in log M between nodes.
- p-value: degrees of freedom = lensing points used. The best mu_K = least T. In a variant its own profile decides p. For curves alone there is no p.
- A tie at any value of V makes FRAGILE. In every variant the whole word is worked out again from its own T and Zf; the tag [NO TEST THERE] is printed but a changed tag is not a changed word.

## Known answers and sabotage
Section 7's controls 1 to 5. A published row: the covariance diagonal must return the released error column; SPARC's V_flat must come back from the outer curves within 5 per cent (median); NWT32R's row "noE+0.0, law alone" at 0.1, 0.2, 0.35 Mpc (+0.133, +0.184, +0.192 canonical; +0.094, +0.145, +0.152 alt) within 0.03 dex.
Sabotage 1 (curves): Vobs replaced by the model at A = 1, mu_K = 3.5, errors a tenth: the curves-alone word must change. Sabotage 2: section 7's number 6. Separate output files.

## Tolerances for the later comparison (fixed now)
| number | agree within |
|---|---|
| section 2's table | 0.02 per Mpc |
| M(R_3)/M_b | 0.3 per cent |
| SPARC galaxies | same names; points: total within 2 |
| A together | 0.15 s; s within 10 per cent |
| D_S | 0.5 or 10 per cent, the larger |
| chi2_L | 0.5; d 0.01 dex; p 0.03 |
| T | 0.7 or 10 per cent, the larger |
| Z, Zf | 0.15 or 5 per cent, the larger |
| arms' added ESD | 0.1 of the point's error |
| mock shares | 7 points of a hundred |
| words, FRAGILE, list of what turns the word | the same |

Expected from me: curves alone NO POWER or no use below 4 (0.75); joint word GAP LEFT 0.55, CANNOT TELL 0.25.

Termination line: OPR6B; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
