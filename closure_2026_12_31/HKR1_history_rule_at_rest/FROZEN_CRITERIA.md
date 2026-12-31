# HKR1, frozen page: a history rule for how much cold charge a body holds, tested at rest

Written and committed on 31 December 2026 before the program was run. Information only; it adopts nothing and moves no gate word. kappa = 1/2, 5.41 and L* are FITTED. Alt only (a0 = 3490.54 (km/s)^2/kpc, LTF1's rules). Cold dark energy, never a particle.

## Why

Read together, the record's failures are all about the AMOUNT of cold charge a body holds (OSS1, SFD1, the synthesis of 31 December). Today the amount is set by the stars' present pull: charge on the law out to where the stars' pull falls to E1 - D(E1) = 0.0057 a0 (LTF1 RULES.md section 5). By that rule 11 or 12 of the 26 satellites get no charge and all are too light (LSS1). With no limit on supply (FWT1's body F) they come within a hair of the weight. This page replaces the present-pull edge with an edge set by when the body formed. It tests the replacement at rest only. Keeping charge in motion (galaxies in clusters, CLO1's shared push) is not tested here: its programs wait on the grid fault (LTC1, SSF2).

## The rule (no fitted constant)

A body holds cold charge on the law of the rules (D from E - D = g, D = max(D0, E/(1+E)) + eps E, g the pull of its ordinary matter over a0), out to the radius r_e where the **mean density of all it holds inside r_e (ordinary + cold) falls to Delta rho_m (1 + z_f)^3**. Beyond r_e it holds nothing more.
- Delta = 200 (the usual density of a collapsed lump; set by hand, not fitted).
- rho_m = Omega_m rho_crit,0, Omega_m = 0.315, rho_crit,0 = 2.7754e11 h^2 Msun/Mpc^3, h = 0.674: 39.71 Msun/kpc^3.
- z_f: the redshift by which the body's stars mostly formed, taken as a measured input by class: **ultra-faint satellites 6, classical satellites 3, field discs and ultra-diffuse galaxies 1.**

Plainly: a body formed early, when the cosmos was denser, has its edge set by a denser background.

## What is computed

1. **The 26 satellites** (SDR1's list, FWT1's reader, LSS1's program for stars (Hernquist, as the rules), spread and grade). Grade as LSS1: G = median log10 measured / predicted spread, n = number 3 errors or more off.
2. **The 203 gas-rich ultra-diffuse galaxies** (OSS1's samples). Ordinary mass M_b(<r) = M_b min(1, r/R), R as OSS1. Model offset at R: log10 of the pull with the rule over the pull with no edge (body F), median.
3. **All SPARC discs** of OSS1 (quality 1 or 2, inclination 30 degrees or more) and OSS1's dwarf bin. Ordinary mass from V_bar(r) up to the last point, constant beyond. Median log10 g_obs / g_mod at the last point.
4. **LTF1's two galaxies** (3e10, Re 3; 1e11, Re 5; Hernquist): cold mass with the rule over cold mass by RULES.md section 5. Shown only (it says which way the rule moves the galaxies in clusters).

## Lines (each part has its own word; there is no overall pass)

- **Satellites:** THE RULE GIVES THE WEIGHT if |G| <= 0.10 and n <= 3; else TOO LIGHT (G > 0) or TOO HEAVY.
- **Ultra-diffuse galaxies:** SLOWER AS MEASURED if the median offset is in [-0.53, -0.22]; NOT SLOWER if above -0.22; TOO SLOW if below -0.53.
- **SPARC:** KEPT if |median log10 g_obs / g_mod| <= 0.10 both in all discs and in the dwarf bin; else BROKEN.

## Known answers, checked first; if one fails the word is NOT EVALUABLE

1. With Delta = 1e-12 (no edge) the satellites give body F of LSS1: G +0.108, 4 off, to 0.005 and exactly.
2. rho_m = 39.71 Msun/kpc^3 to 0.01.
3. The rules' 3e10 galaxy with RULES.md's edge: cold mass 3.89016e11 (LSS1's check 3) to 1e-4 relative.

## Mutation, written to a separate output

Delta x 1e4 (edges pushed far in): the satellites' word must be TOO LIGHT. If not, NOT EVALUABLE.

## Rows that carry no vote

Delta 100 and 500; every satellite z_f = 3; field z_f 0.5 and 2; Plummer stars for the satellites.

## What this page cannot say

It is not blind. It is expected, before the run, that the satellites come close to body F and that the ultra-diffuse galaxies, whose edge will lie far outside their gas radius, are NOT SLOWER. If so, the page shows which part a birth rule can mend and which it cannot. Body F is the most a birth rule on the law can give: if body F itself is TOO LIGHT, no birth rule of this kind gives the weight. The z_f are rough class values, not per-galaxy measurements. It says nothing about motion, clusters or form B.
