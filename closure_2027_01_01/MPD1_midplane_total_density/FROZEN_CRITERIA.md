# MPD1 frozen criteria: does ODF1's flattened cold shape already fail on published measurements of the TOTAL mass density in the Galactic midplane at the Sun (the Oort limit)?

2027-01-01. Committed alone, before any program of this lane is written and before any model number of this lane is
computed. **INFORMATION ONLY.** The measurements below are public and partly seen by the project; this lane moves no
gate word. G16 is graded only on blind data under G16-P; G12's density row is a separate registered row and is not
touched. kappa = 1/2, cold share 5.41 and L* are FITTED. Footings canonical (a0 = 9.3603e-11 m/s^2) and alt
(a0 = 1.1312e-10 m/s^2), every number printed on each, never pooled. Cold dark energy, never a particle.

## 0. What was seen before this page (declared)

- ODF1's RESULT (0.058 Msun/pc^3 cold near the Sun, McMillan row, canonical) and `odf1_positivity.out`: the cold
  density in the plane cell at R0 on ODF1's grid, all five rows and both footings (0.058 to 0.116).
- OKZ1's `okz1_colcheck.out`: ODF1's cold profile at R0 on the table grid (0.051 at z = 0, 0.0074 at 1 kpc) and the
  Newtonian baryon density on the same grid (0.0916 at z = 0).
- CFG553's sealed `P3_rho_tot_mid` (PD/QUMOND 0.160 / 0.169; RM-v 0.116 / 0.117; NFW 0.116).
- While choosing the list: the abstracts and tables of the papers in section 3 (values only, as recorded there).
So the rough size of the answer could be guessed before this page. That is why the lane is information only. The lines
below were chosen to be conservative (errors taken on the side facing the model, quadrature sums that ignore
anticorrelations, the 95 % half-width used as 1 sigma where the paper's 1 sigma is smaller).

## 1. Earlier work on the midplane total (not redone)

- OORT1 (d6bee52ba3, a1b5dfd9f3): Oort constants and the law in the plane; no midplane density. Not used.
- KZD1: "the Oort limit is not measured (no slice below |z| = 0.2)". Nothing to build on.
- CFG553: sealed P3_rho_tot_mid for PD (QUMOND phantom disc), RM-v, RM-phi, NFW on McMillan's census. QUMOND, not
  the action's AQUAL field; quoted beside as information.
- DR4LIT7: Khoperskov et al. arXiv:2612.26826 Table C.2 rho(z=0) = 0.105 / 0.113, no error, unscored there; its
  rho_DM assumes a round halo (not like for like with a flattened part). A TOTAL midplane density does not depend on a
  halo shape; that is why this lane uses totals.
- MWF1 / CRD1: the Milky Way fit with free ordinary matter (Bovy & Rix K_z); not a midplane total. Not redone.

## 2. The quantity and the models

**Quantity.** rho_tot(R0, z) = -div g / (4 pi G) at R0 = 8.122 kpc, Sun in the plane, in Msun/pc^3:
(Q0) at z = 0; (Q1) averaged over |z| < 100 pc; (Q2) averaged over |z| < 200 pc. The averages are
Sigma_tot(<z)/(2z), with Sigma_tot(<z) = K_z/(2 pi G) minus the radial term (pillbox).
Cold part: rho_cold = rho_tot - rho_b (the row's own baryons).
Also (Q3) Phi(R0, 400 pc) - Phi(R0, 0) = integral of -g_z from 0 to 0.4 kpc, in km^2/s^2 (for Widmark+2021).

**Models** (each footing alone; words are given for ODF1 only, the rest is information):
- ODF1: ODF1's solver (imported unchanged, eps = 0.003) on its five rows (McMillan 2017 = primary; low, middle1,
  middle2, high = bracket).
- EF: the record's exact AQUAL field tables (PSR1's solver, (R, z) grid, eps = 0), four census rows and McMillan: a
  second program for the same shape.
- RM-v: form B's round reading: rho_b + the round cold density dM_c/dr / (4 pi r^2) at r = R0 (DPS1's cold-mass
  table, four census rows; ODF1's own RM-v class on McMillan).
- H: the predicted LCDM halo (LFL1, four M200, Cautun+20 contraction) on the same census rows: rho_b + dM_dm/dr/(4 pi r^2).
- N: baryons alone.

## 3. Published measurements, chosen now (values as recorded; where read)

Scored (each alone, never averaged across definitions):

| id | paper | value (Msun/pc^3) | sigma used | where |
|---|---|---|---|---|
| M1 | Holmberg & Flynn 2000, MNRAS 313, 209 (astro-ph/9812404), Hipparcos A and F stars | 0.102 | 0.010 (the stated 95 % half-width used as 1 sigma; sec. 4.6 gives 1 sigma 0.006, information) | abstract; sec. 4.6 |
| M2 | Widmark & Monari 2019, MNRAS 482, 262 (arXiv:1711.07504), TGAS, sample S1 | 0.119 | +0.015 / -0.012 | abstract; Table 3 |
| M3 | Schutz et al. 2018, PRL 121, 081101 (arXiv:1711.03103), A stars, no dark disc: rho_b + rho_DM | 0.088 + 0.038 = 0.126 | up 0.0134, down 0.0162 (quadrature) | Table II |
| M4 | same, F stars | 0.088 + 0.019 = 0.107 | up 0.0139, down 0.0130 | Table II |
| M5 | same, early G stars | 0.085 + 0.004 = 0.089 | up 0.0122, down 0.0072 | Table II |
| M6 | Buch, Leung & Fan 2019, JCAP 04, 026 (arXiv:1808.05603), Gaia DR2, A stars: rho_b + rho_DM | 0.088 + 0.016 = 0.104 | 0.0122 | Table 5 |
| M7 | same, F stars | 0.089 + 0.039 = 0.128 | 0.0106 | Table 5 |
| M8 | same, G stars | 0.087 + 0.011 = 0.098 | up 0.0122, down 0.0114 | Table 5 |
| M9 | Widmark et al. 2021, A&A 653, A86 (arXiv:2105.14030), Gaia EDR3 phase spirals: Phi(400 pc) | 301.8 km^2/s^2 | 6.0 | sec. 6, eqs. 29-30 |

Teams: {M1}, {M2}, {M3-M5}, {M6-M8}, {M9}. M3-M8 share a baryon prior (McKee+15 / Kramer & Randall) and the TGAS/DR2
local sample; they are different analyses and count as two teams, never added.

Information only, not scored:
- Khoperskov et al. 2026 (arXiv:2612.26826) Table C.2: 0.105 / 0.113, no error given (as DR4LIT7).
- McKee, Parravano & Hollenbach 2015 (ApJ 814, 13; arXiv:1509.05334): all matter 0.097 +- 0.013. It is census plus a
  dark density inferred from K_z at 1-1.1 kpc with a constant dark density, so not a midplane dynamical measurement and
  not like for like with a flattened part.
- Papers that give only a dark density from data at hundreds of pc to kpc under a round or constant halo (Bovy &
  Tremaine 2012; Bienayme+2014; Sivertsson+2018; Guo+2020; Salomon+2020 (not located); Widmark+2021's rho_DM): not like
  for like, not scored (DR4LIT7's warning).
- Widmark 2019 (A&A 623, A30): no total with an error; its "surplus 5-9 Msun/pc^2" is information.

**Census systematic.** The baryon midplane density is the largest systematic. ODF1's cold part (the thing tested) is
added to each census separately:
- (C-own) the row's own baryons (ODF1's rho_b at (R0, 0)).
- (C-McKee) McKee+15: gas 0.041 + stars with remnants and brown dwarfs 0.043 = 0.084, sigma 0.006 (10 % on each, in
  quadrature; their sec. 4.4 and 5.4).
- (C-HF) Holmberg & Flynn 2000's visible disc: 0.095 (abstract), sigma 0.010 (assumed here, about 10 %).
For C-McKee and C-HF the census sigma is added in quadrature to the measurement's sigma. M9 (a potential) is scored on
C-own only (a potential needs the baryon profile, not one number).

## 4. The line and the words

n = (model - measurement) / sigma_facing (the measurement's sigma on the side facing the model, with the census sigma in
quadrature for C-McKee and C-HF). **A measurement is in tension with a model at |n| > 3 on Q0 AND on Q1** (both, so
that what the paper's "midplane" means cannot make the tension). Q2 is printed beside. Each measurement alone.

T(row, census, footing) = number of teams with at least one measurement in tension (same sign of n within a team
required; a team whose members disagree in sign is not counted).

Words for ODF1's flattened shape, per footing:
- **FLATTENED SHAPE IN TENSION**: T >= 2 for every one of the five rows and every one of the three census choices.
  Name the measurements and the sigmas.
- **CONSISTENT**: T = 0 for every row and every census choice.
- **CANNOT TELL**: anything else (the census or the row moves the answer across the line: systematics exceed the gap).

## 5. Surface density of the cold part, and dark-disc limits (task 3)

Printed: Sigma_cold(<200 pc) and Sigma_cold(<1.1 kpc) (both sides of the plane), and the half-density height h_1/2 of
rho_cold(z) - rho_cold(0.4 kpc).

Like for like with the thin-dark-disc limits: those limits are for an extra component on top of the baryons and a
CONSTANT dark density, fitted within a few hundred pc. The part of ODF1's cold column that a constant cannot absorb
within that window is Sigma_thin = integral over |z| < 0.4 kpc of [rho_cold(z) - rho_cold(0.4 kpc)] dz.
Scored limit: Widmark+2021 (sec. 6), 95 %: 4.13 (h = 20 pc), 4.56 (h = 50 pc), 5.59 (h = 100 pc) Msun/pc^2; the limit
used is the one at the tabulated h nearest to ODF1's h_1/2 (above 100 pc: the 100-pc value, said to be a stretch).
Word: **DARK-DISC LIMIT EXCEEDED** if Sigma_thin is above it on every row, **WITHIN** if below on every row,
**CANNOT TELL** otherwise. Information beside: Schutz+2018 (~6-7 at h ~ 10 pc, Bayesian, supplement); Buch+2019
(5-12 excluded for h < 100 pc). If ODF1's excess is much thicker than the limits' scale heights, the page says the
comparison is a stretch.

## 6. Known answers, second way, convergence, sabotage

- **K1** ODF1's own number: the cold density in the plane cell at R0 on ODF1's grid f = 1, McMillan row, reproduces
  0.0577 (canonical) and 0.0663 (alt) to 1 %.
- **K2** Baryons alone: (a) rho_b(R0, 0) from the record's density functions reproduces McMillan 2017's midplane
  computed by hand from his parameters (thin + thick discs + HI + H2) to 1 %; (b) the Newtonian solve on McMillan gives
  -div g_N/(4 pi G) - rho_b at the plane within 2 % of rho_b (i.e. a cold part of zero).
- **K3 second way** for div g at the plane: (A) Gauss per cell (the finite-volume flux of the solved potential, ODF1's
  discretisation), extrapolated to z = 0 in the cell centres; (B) pillbox Sigma_tot(<z)/(2z) from the interpolated
  field (K_z and the radial term), extrapolated to z -> 0. A and B agree to 3 % on every row and footing (finest grid).
  (C) information: finite differences of the record's EF tables (another program).
- **K4 convergence**: grids f = 1 and f = 2 (f = 3 if memory allows); the Q0 value on the finest grid differs from the
  next by < 3 %, else the word uses the finest grid with the difference added to the model as an error in quadrature.
- **Sabotages (must bite):** S1 a0 doubled in the ODF1 solve (K1 must fail); S2 rho_b subtracted twice (K2b must fail);
  S3 the plane value replaced by the value at z = 0.3 kpc (K1 must fail). One that does not bite makes the lane word
  NOT SOUND (the numbers are still printed).

## 7. Tags

COMPUTED (scripts + sha256), FITTED (kappa, 5.41, L*), quoted (the measurements, with places). No theorem is claimed;
no Lean file unless a lemma is stated. Departures go in DEPARTURES.md; a line changed after a number is seen is
POST_HOC and cannot turn a word.
